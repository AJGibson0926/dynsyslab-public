# Writing math that renders

Rules for LaTeX in Markdown files (reports, docs, notes) and in chat, so that the Claude desktop app shows it typeset
instead of raw. They were measured on the app's own renderer (version 1.9903, 2026-12-15), not guessed.
`tools/maintenance/mathlint.py` checks them and fixes the mechanical cases. Run it on every Markdown file with math before
delivering it:

```powershell
py -3.12 tools/maintenance/mathlint.py docs/reports/<topic>/*.md
```

```powershell
py -3.12 tools/maintenance/mathlint.py --fix docs/reports/<topic>/*.md
```

`--fix` rewrites what it can and lists what is left for a person. After `--fix`, read the diff: a stray dollar sign in
prose (a price) shifts every pair after it, and the fixer then leaves the paragraph alone rather than guess.

## How the app renders a file

1. Markdown is parsed first. Backslash escapes in ordinary text are applied *before* math is looked for, so inside
   `$...$` the backslash of `\,` `\;` `\!` `\{` `\}` `\|` `\ ` `\\` `\%` and `\#` disappears. Display math between
   `$$` lines is protected.
2. Each `$` is paired with the next `$`. Each pair is shown to a guard that decides whether it is math. A rejected
   pair stays raw text, and its closing `$` becomes the opening of the next pair, so one bad span can leave the rest
   of the paragraph raw.
3. `$$...$$` counts as display math only when it is a paragraph of its own.

Chat on the same app version is more lenient (it keeps `$DR(g)$` and `$2\pi$`), but the rules below are safe in both.
Write one way everywhere.

## The rules

| # | Rule | Raw | Renders |
|---|---|---|---|
| 1 | Inline math is short: at most 60 characters. Longer goes to display math. | a whole equation inline | `$$...$$` paragraph |
| 2 | No backslash before punctuation inside `$...$`. Use the spelled-out command. | `$a\,b$`, `$\{0\}$` | `$a\thinspace b$`, `$\lbrace0\rbrace$` |
| 3 | A span must look like math to the guard: a single letter, or contain one of `\ ^ { } = < > \| ! +`, or a subscript `x_1`. | `$DR(g)$`, `$Rf$`, `$K(u,v)$` | `$DR(g){}$`, `$Rf{}$`, `$\mathrm{D}R(g)$` |
| 4 | A capital with a capital subscript needs braces. | `$F_E$` | `$F_{E}$` |
| 5 | Plain numbers are text, not math. | `$2$`, `$1/2$`, `$0.4498$` | 2, 1/2, 0.4498 |
| 6 | A span may not start with `{`, nor with `(` unless a command follows. | `${2}\pi$`, `$(u,v)$` | `$2\pi$`, `$\left(u,v\right)$` |
| 7 | No space just inside a delimiter. No operator, `(`, `{`, `,` or `\` at the end. | `$ x$`, `$E =$` | `$x$`, `$E$ =` |
| 8 | No plain word of four or more letters, and no `%`, outside braces and commands. | `$7.9\%\to0.26\%$` | 7.9% → 0.26% |
| 9 | No letter or digit glued to a `$` on the outside. | `$\mu$m`, `span$(U)$` | `$\mu\mathrm{m}$`, `span $(U)$` |
| 10 | No `"`, `@`, `#`, backtick, or `''` inside a span. | `$V''$` | `$V^{\prime\prime}$` |
| 11 | No `*` inside inline math (Markdown takes it for emphasis). | `$u^*$` | `$u^{\ast}$` |
| 12 | In a table row, a bar inside math ends the cell. Use `\vert` or `\lvert`, `\rvert`. | `$\|x\|$` in a cell | `$\vert x\vert$` |
| 13 | Display math is its own paragraph: a blank line before and after, also inside list items (indented). | text `$$a=b$$` text | blank, `$$a=b$$`, blank |
| 14 | A row break inside an inline matrix is `\cr`, not `\\`. | `$\begin{pmatrix}a\\b\end{pmatrix}$` | `...a\cr b...` |
| 15 | Dollar amounts in prose: write "5 USD". A price makes a stray `$` that pairs with the next math. | `about $1.25, then $x$` | `about 1.25 USD, then $x$` |
| 16 | Never put math inside backticks. The tables here show spans in backticks only to display the source; in chat and in prose the span is bare. | `` `$\Lambda_\ast$` `` | `$\Lambda_\ast$` written without the backticks |
| 17 | No hyphen or quotation mark glued to a `$` on the outside. | `time-$\Delta$`, `“$\lbrace0\rbrace$”` | `time step $\Delta$`, the set $\lbrace0\rbrace$ without quotes |

Inside display math (rule 13) none of rules 2–12 apply: `\,` and `\{` are safe there.

## Recipes

- An equation with a sum, a fraction of sums, two relations, or anything over about 40 characters: display math.
- A list of values: plain text with Unicode signs (−1.2675, −1.8125, ±0.00008, →), one short span for the symbol:
  `$2^k\Lambda$` = 0.68436, 0.68684.
- A function application the guard rejects: add `{}` at the end (`$DR(g){}$`) or upright the operator
  (`$\mathrm{D}R(g)$`).
- Absolute values: `$\vert x\vert$` or `$\lvert x\rvert$` everywhere. In tables these are the only safe forms.
- Too long for a table cell: name a piece and define it next to the formula (`$P=c_2\cos2\theta+c_0$`,
  `$c_2=\tfrac14-\tfrac{a^2}{8}$`).

## Log of failures

Add a line here whenever a render failure is found, with the rule it broke, so it is not repeated.

| Date | Seen | Rule |
|---|---|---|
| 2026-11-23 | `$1/\lvert n\Omega'(E_n)\rvert$` raw in chat | 3 (older app: digit-leading) |
| 2026-12-09 | a display glued to the line before it left the whole paragraph raw | 13 |
| 2026-12-09 | `$\omega\times$lag` raw | 9 |
| 2026-12-14 | `$\mathbb R\setminus\{0\}$` raw: Markdown ate the `\{` | 2 |
| 2026-12-14 | the fix for it left `\rbrace $` with a space before the `$` | 7 |
| 2026-12-15 | `$DR(g)$`, `$Rf$`, `$2$`, `$0.4498$`, `$F_E$` raw in the renormalization reports | 3, 4, 5 |
| 2026-12-15 | inline `$\mathcal K(a\varphi+b\chi)=a\,\mathcal K\varphi+\dots$` raw: 81 characters, and `\,` eaten | 1, 2 |
| 2026-12-15 | `$$...$$` in the middle of a paragraph shown as raw dollars | 13 |
| 2026-12-15 | the advice `${2}\pi$` from 2026-11-23 is now itself rejected (starts with `{`) | 6 |
| 2026-12-15 | `\Lambda_st` with an invisible BEL: a Python edit wrote `\ast` through a non-raw string, so `\a` became a control character; mathlint now flags control characters | mathlint rule 6 |
| 2026-12-15 | every chat span shown as code with its dollars: I wrapped `$...$` in backticks, copying the style of this file's tables | 16 |
| 2026-12-15 | chat: `$0$` and `$1$` raw, and the shifted pairing left `$e^{i\omega}$` raw later in the same paragraph | 5 (cascade, step 2 above) |
| 2026-12-15 | chat: `time-$\Delta$`, `eigenvalue-$0$` and `“$\lbrace0\rbrace$”` raw | 17 |
| 2026-12-16 | chat: `$DR(f)$` raw; the app's guard now rejects it too (line 29 above is out of date) | 3 |
| 2026-12-16 | chat: `period-$2^n$` and `depth $n$”` raw again: check every span's outside neighbours before sending | 17 |
