# The Wave Equation — From Scratch

The standalone code companion to the video
**"The Wave Equation — Where Vibrations Come to Life."**

One short Python file solves the 1-D wave equation and animates it —
no black box, no heavy dependencies. Just numpy and matplotlib.

![wave](https://img.shields.io/badge/python-3.8%2B-blue) ![deps](https://img.shields.io/badge/deps-numpy%20%2B%20matplotlib-brightgreen)

---

## The equation

```
∂²u/∂t²  =  c²  ∂²u/∂x²
```

The acceleration of each point on a string is proportional to how
**curved** the string is there. Curvature pulls it back toward
straight — and that tug, rippling from point to point, is a wave.

The entire solver is two lines:

```python
u_new = 2*u - u_old + CFL**2 * (u[i+1] - 2*u[i] + u[i-1])
```

That neighbour comparison `u[i+1] - 2u[i] + u[i-1]` *is* the curvature.

---

## Run it

```bash
pip install numpy matplotlib
python wave_equation.py            # interactive menu
```

Or launch a demo directly:

```bash
python wave_equation.py fixed      # pulse reflects off a FIXED end  → inverts
python wave_equation.py free       # pulse reflects off a FREE  end  → upright
python wave_equation.py standing   # a single vibration mode
python wave_equation.py blowup     # CFL > 1 → the simulation explodes
```

---

## What each demo shows

| demo | what you see | the idea |
|------|--------------|----------|
| `fixed` | a pulse hits a pinned wall and comes back **upside down** | a fixed end must stay at `u = 0`, so the reflection inverts to cancel there |
| `free`  | the same pulse comes back **upright** | a free end has zero slope, not zero height — same equation, opposite reflection |
| `standing` | a shape that oscillates in place | a single mode / eigenmode; the still points are **nodes** |
| `blowup` | the wave "skips" grid points and blows up | the **CFL condition**: `c·Δt/Δx` must stay ≤ 1 |

---

## Things to try (this is the whole point)

Open `wave_equation.py` and change:

- **`CFL`** — the stability number. Below 1 is stable; set it to `1.05`
  and run any demo to watch it explode. This is the Courant condition,
  the hard way.
- **`c`** — the wave speed. Faster `c` → faster reflections.
- **the mode number `m`** in `demo_standing()` — try 1, 2, 5, and count
  the nodes.
- **`free_right`** — flip a fixed end to a free end and watch the
  reflection change from inverted to upright.
- **the pulse position** in `gaussian_pulse(center=...)`.

Break it, fix it, make it yours.

---

## How it works (30 seconds)

1. Chop the string into `N` points.
2. Replace the curvature `∂²u/∂x²` with the neighbour comparison
   `u[i+1] - 2u[i] + u[i-1]` (divided by `Δx²`).
3. Replace the acceleration `∂²u/∂t²` the same way, across three
   moments in time — past, present, future.
4. Rearrange for the future value. That's the update rule above.
5. Fixed ends are held at `u = 0`; free ends copy their neighbour
   (zero slope).

---

## Part of a series

**Math Engineers Actually Use** — every equation derived from first
principles, every animation computed in open Python.

Fourier gave the frequencies → eigenvalues gave the shapes → the wave
equation makes them move.

▶ Video: (https://youtu.be/Nw6bQ_J4xlY)
📺 Channel / playlist: [ADD LINK]

---

## License

MIT — do anything you like with it. A credit or a link back is
appreciated but not required.
