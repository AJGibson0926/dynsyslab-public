"""Reproduce the 18 figures in Ross, Odell, and Cremer (2009) with DynSysLab."""
import argparse
import json
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.ticker import MaxNLocator
import numpy as np
from scipy.optimize import brentq, root


PAPER = "https://abacus.bates.edu/~sross/Shadow%20Curves%2047022900.pdf"
PERIOD_COLORS = ["#a34e59", "#aa6e1b", "#517a4a", "#308599", "#7464aa", "#b25c84"]


def iterate(x, c, n, family):
    """Value and analytic derivatives with respect to the seed and parameter."""
    multiplier, sensitivity = 1., 0.
    for _ in range(n):
        if family == "myrberg":
            derivative, forcing, value = 2*x, 1., x*x+c
        else:
            derivative, forcing, value = c*np.cos(x), np.sin(x), c*np.sin(x)
        x, multiplier, sensitivity = value, derivative*multiplier, derivative*sensitivity+forcing
    return x, multiplier, sensitivity


def solve_landmark(period, multiplier, guess, family):
    def equations(u):
        c, x = u
        value, slope, _ = iterate(x, c, period, family)
        return value-x, slope-multiplier

    solution = root(equations, guess, tol=2e-12)
    if np.linalg.norm(equations(solution.x), ord=np.inf) > 1e-10:
        raise RuntimeError(f"Landmark did not converge from {guess}")
    return [float(v) for v in solution.x]


def landmarks():
    beta = solve_landmark(5, 1, (-1.6244, -.5998), "myrberg")
    delta = solve_landmark(5, -1, (-1.6284, -.5853), "myrberg")
    gamma = brentq(lambda c: iterate(0., c, 5, "myrberg")[0], -1.626, -1.625)
    mu = brentq(lambda c: iterate(0., c, 10, "myrberg")[0], -1.630, -1.629)
    m = brentq(lambda c: iterate(0., c, 5, "myrberg")[0] - iterate(0., c, 3, "myrberg")[0],
               -1.840, -1.838)
    x = iterate(0., m, 4, "myrberg")[0]
    repeller = brentq(lambda x: iterate(x, gamma, 5, "myrberg")[0]-x, -.613, -.603)
    continuing = brentq(lambda x: iterate(x, mu, 5, "myrberg")[0]-x, -.591, -.580)
    _, slope, intercept = iterate(x, m, 2, "myrberg")
    psi = solve_landmark(2, 1, (-2.262, 2.029), "negative_sine")
    # The pitchfork lies on the symmetric 2-cycle x -> -x. Solving that
    # equation together with f'(x)=1 selects the symmetry-breaking event.
    def pitchfork(u):
        c, x = u
        return c*np.sin(x)+x, c*np.cos(x)-1
    sol = root(pitchfork, psi, tol=1e-12)
    if np.linalg.norm(pitchfork(sol.x), ord=np.inf) > 1e-10:
        raise RuntimeError("Negative sine pitchfork did not converge")
    sine_beta = brentq(lambda c: iterate(np.pi/2, c, 2, "negative_sine")[0]-np.pi/2,
                      -2.45, -2.44)
    sine_m = brentq(lambda c: sum(iterate(np.pi/2, c, n, "negative_sine")[0] for n in (3, 4)),
                   -2.90, -2.65)
    return {
        "quadratic_period5_saddle_node": beta,
        "quadratic_period5_superstable": [gamma, iterate(0., gamma, 3, "myrberg")[0]],
        "quadratic_period5_flip": delta,
        "quadratic_period5_repeller_at_gamma": [gamma, repeller],
        "quadratic_period5_repeller_at_mu": [mu, continuing],
        "quadratic_period10_superstable": [mu, iterate(0., mu, 3, "myrberg")[0],
                                            iterate(0., mu, 8, "myrberg")[0]],
        "quadratic_misiurewicz": [m, x],
        "quadratic_crossing_recurrence": {
            "multiplier": slope, "intercept": intercept, "p_slope": intercept/(1-slope),
            "q_slopes": {f"Q{n}": iterate(0., m, n, "myrberg")[2] for n in range(4, 13, 2)}
        },
        "sine_pitchfork": sol.x.tolist(),
        "sine_shared_superstable": [-np.pi/2, np.pi/2],
        "sine_separate_superstable": [sine_beta, np.pi/2, -np.pi/2],
        "sine_misiurewicz": [sine_m, iterate(np.pi/2, sine_m, 4, "negative_sine")[0]]
    }


class Reproduction:
    def __init__(self, cli, output):
        self.cli, self.output = cli, output
        self.parameters = {}
        self.output.mkdir(parents=True, exist_ok=True)

    def query(self, name, operation, family, first, last, **settings):
        request = dict(schema="dynsyslab.analytic-query/v1", operation=operation,
                       family={"name": family}, first=first, last=last, **settings)
        self.parameters[name] = request
        source = self.output / f"{name}.request.json"
        source.write_text(json.dumps(request, indent=2)+"\n", encoding="utf-8")
        command = subprocess.run([str(self.cli), "analytic", str(source)],
                                 check=True, capture_output=True, text=True, encoding="utf-8")
        data = json.loads(command.stdout)
        return data.get("payload", data)

    def panel(self, n, heading, bounds, labels=(r"$c$", r"$x$"), equal=False):
        x0, x1, y0, y1 = bounds
        fig, ax = plt.subplots(figsize=(5.1, 4.9), layout="constrained")
        ax.set(xlim=(x0,x1), ylim=(y0,y1), xlabel=labels[0], ylabel=labels[1],
               title=f"{n}. {heading}")
        ax.grid(color="#e2e5e9", linewidth=.6)
        ax.set_axisbelow(True)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=7))
        ax.ticklabel_format(useOffset=False, style="plain")
        if equal:
            ax.set_aspect("equal", adjustable="box")
        return fig, ax

    def save(self, fig, n):
        fig.savefig(self.output / f"figure-{n:02d}.png", dpi=200)
        plt.close(fig)
        print(f"Reproduced figure {n}", flush=True)

    def orbit(self, n, family, bounds, heading, seed=None, samples=225):
        options = {"points":1801, "max_period":1, "iterates":1,
                   "orbit_transient":1550, "orbit_samples": samples}
        if seed is not None:
            options["orbit_initial"] = seed
        data = self.query(f"figure-{n:02d}", "map_shadow_curves", family, *bounds[:2], **options)
        x = np.asarray(data["q_curves"]["x"])
        y = np.asarray(data["samples"], dtype=float)
        fig, ax = self.panel(n, heading, bounds)
        ax.scatter(np.repeat(x, samples), y.ravel(), s=.12, c="#1e2734", alpha=.12, linewidths=0)
        self.save(fig, n)

    def p_curves(self, key, family, bounds, periods, points):
        return self.query(key, "map_p_curves", family, *bounds[:2], points=points,
                          periods=periods, state_first=bounds[2], state_last=bounds[3],
                          )["curves"]

    def q_curves(self, key, family, bounds, order, points=2001):
        return self.query(key, "q_curves", family, *bounds[:2], points=points, iterates=order)

    @staticmethod
    def paint_p(ax, data, style):
        segments, colors, widths = [], [], []
        for curve in data:
            period = int(curve["period"])
            xy = np.column_stack((curve["x"], curve["y"]))
            if style == "stability":
                radius = np.asarray(curve["spectral_radius"])
                for stable in (False, True):
                    keep = (radius < 1) == stable
                    parts = np.split(xy, np.flatnonzero(keep[1:] != keep[:-1])+1)
                    masks = np.split(keep, np.flatnonzero(keep[1:] != keep[:-1])+1)
                    lines = [part for part, mask in zip(parts, masks) if len(part) > 1 and mask[0]]
                    segments.extend(lines)
                    colors.extend(["#b32142" if stable else "#2399b2"]*len(lines))
                    widths.extend([1.15 if stable else .55]*len(lines))
            else:
                segments.append(xy)
                colors.append("#4e5761" if style=="gray" else PERIOD_COLORS[(period-1)%len(PERIOD_COLORS)])
                widths.append(.48 if style=="gray" else .9)
        ax.add_collection(LineCollection(segments, colors=colors, linewidths=widths,
                                         alpha=.59 if style=="gray" else .91))

    @staticmethod
    def paint_q(ax, data, names, mono=False, alpha=1):
        for index, curve in enumerate(c for c in data["curves"] if c["label"] in names):
            color = "#19252f" if mono else PERIOD_COLORS[index % len(PERIOD_COLORS)]
            ax.plot(data["x"], curve["y"], color=color, alpha=alpha, linewidth=1.15,
                    label=curve["label"].replace("Q", "Q ").replace("K", "K "))

    def phase_portrait(self, n, bounds, selections, period, marks=(), show_base=False):
        fig, ax = self.panel(n, f"Iterate of order {period} and the diagonal", bounds,
                             labels=(r"$x$", r"$f_c^p(x)$"), equal=n==5)
        x = np.linspace(*bounds[:2], 6501)
        ax.plot(x, x, color="#7b8694", linewidth=.9, label=r"$y=x$")
        for idx, (label, c) in enumerate(selections):
            y, _, _ = iterate(x, c, period, "myrberg")
            ax.plot(x,y,color=PERIOD_COLORS[idx],linewidth=1.3,label=f"{label} = {c:.6f}")
            if show_base:
                ax.plot(x,iterate(x,c,1,"myrberg")[0],color="#474f59",alpha=.35,label=r"$f_c$")
            self.parameters[f"figure-{n:02d}-{idx}"] = {"c":c, "iterate":period}
        for label, value in marks:
            ax.scatter([value],[value],color="#172630",zorder=5,s=16)
            ax.annotate(label,(value,value),xytext=(5,6),textcoords="offset points")
        ax.legend(loc="best",fontsize=7.8,framealpha=.92)
        self.save(fig,n)

    def verify_native(self, evidence):
        # At c = -2, x = 2 cos(theta) conjugates the map to angle doubling
        # after folding onto its cosine coordinate. f^p has 2^p fixed points.
        chebyshev = self.query("check-chebyshev", "map_p_curves", "myrberg",
                               -2.0000002, -2., points=3, max_period=9)
        counts = {}
        for period in range(1, 10):
            expected = 2**period - sum(n for divisor, n in counts.items() if period % divisor == 0)
            curves = [curve for curve in chebyshev["curves"]
                      if curve["period"] == period and curve["x"][-1] == -2.]
            if len(curves) != expected:
                raise RuntimeError(f"Chebyshev prime period {period}: {len(curves)} != {expected}")
            counts[period] = expected
            for curve in curves:
                x = curve["y"][-1]
                value, derivative, _ = iterate(x, -2., period, "myrberg")
                if abs(value-x) > 8e-10 or abs(derivative-curve["multiplier"][-1]) > 2e-7:
                    raise RuntimeError(f"Chebyshev closure or derivative failed at {x}")

        sine = self.query("check-sine-q-k", "q_curves", "negative_sine", -3.2, -1.2,
                          points=3, iterates=10)
        q, k = sine["curves"][:10], sine["curves"][10:]
        for order, (positive, negative) in enumerate(zip(q, k), 1):
            for c, a, b in zip(sine["x"], positive["y"], negative["y"]):
                direct = iterate(-np.pi / 2, c, order, "negative_sine")[0]
                if abs(a+b) > 1e-15 or abs(b-direct) > 3e-12:
                    raise RuntimeError(f"Negative sine Q/K identity failed at {c}")

        gamma = evidence["quadratic_period5_superstable"][0]
        period_five = self.query("check-twelve-crossings", "map_p_curves", "myrberg",
                                gamma - 1e-8, gamma + 1e-8, points=3, periods=[1, 5])
        count = sum(len(curve["x"]) == 3 for curve in period_five["curves"])
        if count != 12:
            raise RuntimeError(f"Figure 5 diagonal crossings: {count} != 12")
        result = {"chebyshev_prime_period_counts": counts, "negative_sine_q_k_checks": len(k)*len(sine["x"]),
                  "figure5_diagonal_intersections": count}
        (self.output/"verified.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")

    def render(self, land):
        broad = (-2.05,-1.20,-2.2,2.2)
        self.orbit(1,"myrberg",broad,"Critical-orbit diagram")
        p12 = self.p_curves("quadratic-p12","myrberg",broad,list(range(1,13)),761)
        fig,ax=self.panel(2,"Periodic points through period 12",broad)
        self.paint_p(ax,p12,"gray")
        self.save(fig,2)
        qa = self.q_curves("quadratic-q8","myrberg",broad,8)
        gamma, q3 = land["quadratic_period5_superstable"]
        fig,ax=self.panel(3,"First six critical-image curves",broad)
        self.paint_q(ax,qa,{f"Q{n}" for n in range(1,7)})
        ax.axvline(gamma,color=".45",ls=":",lw=.8)
        ax.legend(loc="upper right",fontsize=8)
        self.save(fig,3)
        fig,ax=self.panel(4,"Periodic points and critical images",broad)
        self.paint_p(ax,[p for p in p12 if p["period"]<=6],"period")
        self.paint_q(ax,qa,{f"Q{n}" for n in range(1,9)},mono=True)
        ax.scatter(gamma,q3,color="#121e2c",marker="*",s=45,zorder=5)
        self.save(fig,4)

        beta,saddle = land["quadratic_period5_saddle_node"]
        delta,flip = land["quadratic_period5_flip"]
        mu,m3,m8 = land["quadratic_period10_superstable"]
        self.phase_portrait(5,(-2.03,2.30,-2.03,2.30),[("γ",gamma)],5,show_base=True)
        _, ghost = land["quadratic_period5_repeller_at_gamma"]
        _, continuing = land["quadratic_period5_repeller_at_mu"]
        self.phase_portrait(6,(-.62,-.579,-.62,-.579),
            [("α",-1.622),("β",beta),("γ",gamma),("δ",delta)],5,
            marks=[("S",saddle),("Γ",q3),("D",flip),("G",ghost)])
        pocket=(-1.6316,-1.6229,-.6100,-.5700)
        paths=self.p_curves("quadratic-period5-window","myrberg",pocket,[5,10,17,18,19,20],401)
        qwindow=self.q_curves("quadratic-q28-window","myrberg",pocket,28)
        for n in (7,8):
            title="Period-five saddle-node and doublings" if n==7 else "Critical images at the period-five window"
            fig,ax=self.panel(n,title,pocket)
            self.paint_p(ax,paths,"stability")
            if n==8:
                self.paint_q(ax,qwindow,{"Q3","Q8","Q13","Q18","Q23","Q28"},mono=True)
            for label,c,x in (("S",beta,saddle),("Γ",gamma,q3),("D",delta,flip),("M₃",mu,m3),("M₈",mu,m8)):
                ax.scatter(c,x,color="#172630",s=13,zorder=5)
                ax.annotate(label,(c,x),xytext=(4,5),textcoords="offset points")
            self.save(fig,n)
        local=(-.620,-.569,-.598,-.575)
        self.phase_portrait(9,local,[("δ",delta)],10,marks=[("D",flip)])
        self.phase_portrait(10,local,[("μ",mu)],10,marks=[("M₃",m3),("M₈",m8),("R",continuing)])
        m,center=land["quadratic_misiurewicz"]
        micro=(-1.83946,-1.83906,-1.565,-1.510)
        fig,ax=self.panel(11,"Misiurewicz crossing at the period-two branch",micro)
        self.paint_p(ax,self.p_curves("quadratic-misiurewicz-p2","myrberg",micro,[2],401),"period")
        self.paint_q(ax,self.q_curves("quadratic-misiurewicz-q12","myrberg",micro,12),
                     {f"Q{n}" for n in range(4,13,2)},mono=True)
        ax.scatter(m,center,c="#172630",s=17,zorder=4)
        self.save(fig,11)

        sine=(-3.20,-1.20,-3.20,3.20)
        p7=self.p_curves("negative-sine-p7","negative_sine",sine,list(range(1,8)),601)
        fig,ax=self.panel(12,"Negative-sine periodic points through period seven",sine)
        self.paint_p(ax,p7,"gray")
        self.save(fig,12)
        for n,seed in ((13,np.pi/2),(14,-np.pi/2)):
            self.orbit(n,"negative_sine",sine,f"Negative-sine orbit from {'+' if seed>0 else '−'}π/2",seed)
        sine_zoom=(-3.10,-1.20,.85,3.10)
        sine_paths=self.p_curves("negative-sine-pitchfork","negative_sine",sine_zoom,[2,4,6],801)
        for n in (15,16):
            fig,ax=self.panel(n,"Negative-sine pitchfork" if n==15 else "Intersections of Q and K",sine_zoom)
            self.paint_p(ax,sine_paths,"stability")
            c,x=land["sine_pitchfork"]
            ax.scatter(c,x,color="#172630",zorder=5,s=22)
            if n==16:
                self.paint_q(ax,self.q_curves("negative-sine-q-k","negative_sine",sine_zoom,6),
                             {"Q2","Q4","Q6","K1","K3","K5"})
                for key in ("sine_shared_superstable","sine_separate_superstable","sine_misiurewicz"):
                    ax.axvline(land[key][0],color=".45",ls=":",lw=.8)
                ax.legend(loc="best",fontsize=7.6,ncol=2)
            self.save(fig,n)

        wide=(-2.25,.36,-2.22,2.22)
        # No bounded quadratic dynamics for c>1/4. The remaining panel is empty.
        fig,ax=self.panel(17,"Attracting and repelling periodic points",wide)
        available=(wide[0],.25,*wide[2:])
        self.paint_p(ax,self.p_curves("quadratic-stability-p9","myrberg",available,list(range(1,10)),1001),"stability")
        ax.axvline(gamma,ls=":",lw=.8,c=".45")
        ax.axvline(-1.401155,ls=":",lw=.8,c=".45")
        self.save(fig,17)
        zoom=(-2.05,-1.60,.9,1.45)
        fig,ax=self.panel(18,"Period windows and shadow curves",zoom)
        self.paint_p(ax,self.p_curves("quadratic-stability-magnified-p12","myrberg",zoom,list(range(1,13)),1101),"stability")
        self.paint_q(ax,self.q_curves("quadratic-stability-q5","myrberg",zoom,5),{"Q3","Q5"},alpha=.45)
        self.save(fig,18)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cli",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    recon=Reproduction(args.cli.resolve(),args.output)
    evidence=landmarks()
    (recon.output/"landmarks.json").write_text(json.dumps(evidence,indent=2)+"\n",encoding="utf-8")
    recon.verify_native(evidence)
    recon.render(evidence)
    data={"paper":PAPER,"numerics":"DynSysLab native analytic query",
          "reference_windows":"Estimated from printed ticks where the paper does not specify limits.",
          "queries":recon.parameters}
    (recon.output/"reproduction.json").write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
