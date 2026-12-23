"""Where a running program spends its time: samples the stacks of its busiest threads.

Usage: py -3.12 tools/build/sample_stacks.py PID [SECONDS] [THREADS]

Function names need a .pdb beside the program: relink it with
    LINK="/DEBUG:FULL /INCREMENTAL:NO" bash tools/streams/build.sh STREAM LOG TARGET
(delete the program first). Each thread is stopped for well under a millisecond per sample. Windows, 64-bit, own programs only.
"""
import collections
import ctypes as C
import ctypes.wintypes as W
import sys
import time

k = C.WinDLL("kernel32", use_last_error=True)
d = C.WinDLL("dbghelp", use_last_error=True)
U64, PTR = C.c_uint64, C.c_void_p
k.OpenProcess.restype = k.OpenThread.restype = k.CreateToolhelp32Snapshot.restype = PTR
k.GetThreadContext.argtypes = [PTR, PTR]
for f in ("SuspendThread", "ResumeThread", "CloseHandle"):
    getattr(k, f).argtypes = [PTR]
k.GetThreadTimes.argtypes = [PTR] + [PTR] * 4
k.Thread32First.argtypes = k.Thread32Next.argtypes = [PTR, PTR]
d.SymInitialize.argtypes = [PTR, C.c_char_p, W.BOOL]
d.SymFunctionTableAccess64.restype = PTR
d.SymGetModuleBase64.restype = U64
d.SymGetModuleBase64.argtypes = d.SymFunctionTableAccess64.argtypes = [PTR, U64]
d.SymFromAddr.argtypes = [PTR, U64, PTR, PTR]
d.StackWalk64.argtypes = [W.DWORD, PTR, PTR, PTR, PTR, PTR, PTR, PTR, PTR]


class ThreadEntry(C.Structure):
    _fields_ = [("size", W.DWORD), ("usage", W.DWORD), ("id", W.DWORD), ("owner", W.DWORD),
                ("base", C.c_long), ("delta", C.c_long), ("flags", W.DWORD)]


class Address(C.Structure):
    _fields_ = [("offset", U64), ("segment", W.WORD), ("mode", W.DWORD)]


class Frame(C.Structure):
    _fields_ = [("pc", Address), ("ret", Address), ("frame", Address), ("stack", Address), ("bstore", Address),
                ("table", PTR), ("params", U64 * 4), ("far", W.BOOL), ("virtual", W.BOOL), ("reserved", U64 * 3),
                ("help", C.c_ubyte * 112)]


class Symbol(C.Structure):
    _fields_ = [("size", W.ULONG), ("type", W.ULONG), ("reserved", U64 * 2), ("index", W.ULONG), ("bytes", W.ULONG),
                ("module", U64), ("flags", W.ULONG), ("value", U64), ("address", U64), ("register", W.ULONG),
                ("scope", W.ULONG), ("tag", W.ULONG), ("length", W.ULONG), ("longest", W.ULONG), ("name", C.c_char * 512)]


def threads(pid):
    snapshot = k.CreateToolhelp32Snapshot(4, 0)
    entry = ThreadEntry(size=C.sizeof(ThreadEntry))
    out = []
    more = k.Thread32First(snapshot, C.byref(entry))
    while more:
        if entry.owner == pid:
            out.append(entry.id)
        more = k.Thread32Next(snapshot, C.byref(entry))
    k.CloseHandle(snapshot)
    return out


def used(handle):
    t = [W.FILETIME() for _ in range(4)]
    k.GetThreadTimes(handle, *[C.byref(x) for x in t])
    return sum((x.dwHighDateTime << 32 | x.dwLowDateTime) * 1e-7 for x in t[2:])


def main():
    pid = int(sys.argv[1])
    seconds = float(sys.argv[2]) if len(sys.argv) > 2 else 5
    most = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    process = k.OpenProcess(0x0410, False, pid)     # query and read
    if not process:
        sys.exit(f"cannot open process {pid}")
    d.SymSetOptions(0x2 | 0x4 | 0x10)               # undecorated names, loaded when needed
    d.SymInitialize(process, None, True)
    opened = {i: k.OpenThread(0x004A, False, i) for i in threads(pid)}
    opened = {i: h for i, h in opened.items() if h}
    first = {i: used(h) for i, h in opened.items()}
    time.sleep(2)
    busy = sorted(((used(h) - first[i]) / 2, i) for i, h in opened.items())[::-1][:most]
    lookup = C.cast(d.SymFunctionTableAccess64, PTR), C.cast(d.SymGetModuleBase64, PTR)
    space = C.create_string_buffer(1232 + 16)
    context = (C.addressof(space) + 15) & ~15

    def name(address):
        symbol, offset = Symbol(size=88, longest=500), U64()
        if d.SymFromAddr(process, address, C.byref(offset), C.byref(symbol)):
            return symbol.name.decode(errors="replace")[:110]
        return hex(address)

    for share, thread in busy:
        handle = opened[thread]
        leaves, inside, count, stop = collections.Counter(), collections.Counter(), 0, time.time() + seconds
        while time.time() < stop:
            C.memset(context, 0, 1232)
            C.c_uint32.from_address(context + 48).value = 0x10000B
            if k.SuspendThread(handle) == 0xFFFFFFFF:
                break
            stack = []
            if k.GetThreadContext(handle, context):
                frame = Frame()
                for part, at in ((frame.pc, 0xF8), (frame.frame, 0xA0), (frame.stack, 0x98)):
                    part.offset, part.mode = U64.from_address(context + at).value, 3
                while len(stack) < 40 and d.StackWalk64(0x8664, process, handle, C.byref(frame), context, None, *lookup, None):
                    if not frame.pc.offset:
                        break
                    stack.append(frame.pc.offset)
            k.ResumeThread(handle)
            if stack:
                count += 1
                names = [name(a) for a in stack]
                leaves[names[0]] += 1
                inside.update(set(names))
            time.sleep(0.004)
        print(f"thread {thread}: {share:.2f} of a core, {count} samples")
        for title, counter, rows in (("in", leaves, 8), ("under", inside, 26)):
            for what, n in counter.most_common(rows):
                print(f"  {title:5} {100 * n / max(count, 1):4.0f}%  {what}")


if __name__ == "__main__":
    main()
