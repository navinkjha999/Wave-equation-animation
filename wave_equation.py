"""
wave_equation.py
=====================================================================
The 1-D wave equation, from scratch — the standalone companion to the
video "The Wave Equation — Where Vibrations Come to Life".

    d2u/dt2 = c^2 d2u/dx2

In words: the acceleration of each point on a string is proportional
to how CURVED the string is there. Curvature pulls it back toward
straight, and that tug, rippling from point to point, is a wave.

This one file solves it with a two-line finite-difference scheme and
animates four things with matplotlib (no other dependencies):

    1  a pulse travelling and reflecting off a FIXED end  (inverts)
    2  the same pulse off a FREE end                      (upright)
    3  a standing wave  (a single vibration mode)
    4  the CFL blow-up   (timestep too big -> it explodes)

Run:
    pip install numpy matplotlib
    python wave_equation.py            # menu
    python wave_equation.py fixed      # or pick one directly:
    python wave_equation.py free
    python wave_equation.py standing
    python wave_equation.py blowup

Things to try (this is the whole point — no black box):
    * change c, the wave speed
    * change CFL below 1 (stable) then above 1 (watch it explode)
    * change the pluck position or the mode number m
    * switch a fixed end to a free end and watch the reflection flip
=====================================================================
"""

import sys
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation


# --------------------------------------------------------------------
# Grid and physical setup
# --------------------------------------------------------------------
L = 1.0                 # length of the string
N = 200                 # number of grid points
dx = L / (N - 1)        # spacing between points
c = 1.0                 # wave speed
x = np.linspace(0, L, N)

# CFL = c * dt / dx is the ONE number that controls stability.
# It must be <= 1: a wave may not skip over a grid point in one step.
# Try setting this to 1.05 and running 'blowup'.
CFL = 0.5
dt = CFL * dx / c


# --------------------------------------------------------------------
# Initial shapes
# --------------------------------------------------------------------
def gaussian_pulse(center=0.3, width=0.05):
    """A smooth bump — our travelling pulse."""
    return np.exp(-((x - center) / width) ** 2)


def gaussian_slope(center=0.3, width=0.05):
    """d/dx of the bump, used to launch it moving to the RIGHT."""
    g = gaussian_pulse(center, width)
    return g * (-2 * (x - center) / width ** 2)


def standing_shape(m=3):
    """The m-th vibration mode: a pure sine that fits the fixed ends."""
    return np.sin(m * np.pi * x / L)


# --------------------------------------------------------------------
# The solver  (this is the whole thing)
# --------------------------------------------------------------------
def first_step(u0, v0=None, free_right=False):
    """Special first step from the initial shape u0 and optional
    initial velocity v0 (Taylor expansion for u at t = dt)."""
    u = u0.copy()
    lap = np.zeros_like(u0)
    lap[1:-1] = u0[2:] - 2 * u0[1:-1] + u0[:-2]
    u[1:-1] = u0[1:-1] + 0.5 * CFL ** 2 * lap[1:-1]
    if v0 is not None:
        u[1:-1] += dt * v0[1:-1]
    u[0] = 0
    u[-1] = u[-2] if free_right else 0
    return u


def step(u, u_prev, free_right=False):
    """Leapfrog update — the two lines that ARE the wave equation:
        u_new = 2u - u_old + CFL^2 * (curvature)
    'curvature' is the neighbour comparison  u[i+1] - 2u[i] + u[i-1].
    """
    u_new = np.zeros_like(u)
    u_new[1:-1] = (2 * u[1:-1] - u_prev[1:-1]
                   + CFL ** 2 * (u[2:] - 2 * u[1:-1] + u[:-2]))
    u_new[0] = 0                                   # fixed left end
    u_new[-1] = u_new[-2] if free_right else 0     # right end
    return u_new, u


# --------------------------------------------------------------------
# Animation helper
# --------------------------------------------------------------------
def animate(u_prev, u, title, free_right=False, ylim=1.3,
            frames=600, color="#2DD4BF"):
    fig, ax = plt.subplots(figsize=(10, 4))
    fig.patch.set_facecolor("#0B1221")
    ax.set_facecolor("#0B1221")
    (line,) = ax.plot(x, u, color=color, lw=2.5)
    ax.set_xlim(0, L)
    ax.set_ylim(-ylim, ylim)
    ax.set_title(title, color="white")
    ax.tick_params(colors="#888")
    for s in ax.spines.values():
        s.set_color("#444")

    # mark the right boundary so the reflection is easy to read
    ax.scatter([L], [0],
               color="#FF6F61" if not free_right else "#F5B642",
               zorder=5,
               label="fixed end" if not free_right else "free end")
    ax.legend(loc="upper right", facecolor="#0B1221",
              labelcolor="white", edgecolor="#444")

    state = {"u": u, "u_prev": u_prev}

    def update(_):
        # a few solver steps per drawn frame, so it plays at a nice pace
        for _ in range(3):
            state["u"], state["u_prev"] = step(
                state["u"], state["u_prev"], free_right)
        line.set_ydata(state["u"])
        return (line,)

    anim = animation.FuncAnimation(fig, update, frames=frames,
                                   interval=20, blit=True)
    plt.tight_layout()
    plt.show()
    return anim


# --------------------------------------------------------------------
# The four demos
# --------------------------------------------------------------------
def demo_fixed():
    """Pulse reflecting off a fixed end — it comes back INVERTED,
    because the wall must stay pinned at zero."""
    u_prev = gaussian_pulse()
    u = first_step(u_prev, v0=-c * gaussian_slope(), free_right=False)
    animate(u_prev, u, "Fixed end: the reflection FLIPS",
            free_right=False, color="#2DD4BF")


def demo_free():
    """Pulse reflecting off a free end — it comes back UPRIGHT.
    Same equation, same energy: only the boundary condition changed."""
    u_prev = gaussian_pulse()
    u = first_step(u_prev, v0=-c * gaussian_slope(), free_right=True)
    animate(u_prev, u, "Free end: the reflection stays UPRIGHT",
            free_right=True, color="#2DD4BF")


def demo_standing():
    """A single vibration mode: it doesn't travel, it oscillates in
    place. The still points are nodes. Try changing m."""
    m = 3
    u_prev = standing_shape(m)
    u = first_step(u_prev, v0=None, free_right=False)
    animate(u_prev, u, f"Standing wave (mode m = {m})",
            free_right=False, color="#F5B642")


def demo_blowup():
    """Set CFL above 1 and the scheme becomes unstable: the wave
    'skips' grid points and the errors feed on themselves. This is
    the famous Courant condition, shown the hard way."""
    global CFL, dt
    CFL = 1.05                       # <-- above the stability limit
    dt = CFL * dx / c
    u_prev = gaussian_pulse()
    u = first_step(u_prev, v0=-c * gaussian_slope())
    animate(u_prev, u, "CFL = 1.05 > 1 : UNSTABLE (watch it explode)",
            ylim=5, frames=120, color="#FF6F61")


DEMOS = {
    "fixed": demo_fixed,
    "free": demo_free,
    "standing": demo_standing,
    "blowup": demo_blowup,
}


def main():
    if len(sys.argv) > 1 and sys.argv[1] in DEMOS:
        DEMOS[sys.argv[1]]()
        return
    print(__doc__.split("Run:")[0])
    print("Pick a demo:")
    print("  1  fixed     pulse reflecting off a fixed end (inverts)")
    print("  2  free      pulse reflecting off a free end  (upright)")
    print("  3  standing  a single vibration mode")
    print("  4  blowup    CFL > 1, the unstable case")
    choice = input("\nnumber or name: ").strip().lower()
    key = {"1": "fixed", "2": "free", "3": "standing",
           "4": "blowup"}.get(choice, choice)
    if key in DEMOS:
        DEMOS[key]()
    else:
        print("unknown choice:", choice)


if __name__ == "__main__":
    main()
