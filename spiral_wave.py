import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

# Domain and numerical parameters (satisfies 2D CFL condition)
N = 200
dx = 0.25
dt = 0.01
b, eps = 0.02, 0.02

x = np.arange(N) * dx
y = np.arange(N) * dx
X, Y = np.meshgrid(x, y)

# Circular non-conducting scar obstacle (D = 0 inside disk)
scar_mask = (X - 25.0) ** 2 + (Y - 21.0) ** 2 <= 3.5**2
D_scar = np.where(scar_mask, 0.0, 1.0)


def laplacian_9pt(field):
    """Isotropic 9-point finite-difference Laplacian with zero-flux Neumann BCs."""
    p = np.pad(field, pad_width=1, mode="edge")
    cardinal = p[:-2, 1:-1] + p[2:, 1:-1] + p[1:-1, :-2] + p[1:-1, 2:]
    diagonal = p[:-2, :-2] + p[:-2, 2:] + p[2:, :-2] + p[2:, 2:]
    return (4.0 * cardinal + diagonal - 20.0 * field) / (6.0 * dx**2)


def simulate(a_val=0.75, use_scar=False, steps=3500, record_every=None):
    """Integrate the 2D Barkley-FitzHugh-Nagumo reaction-diffusion system."""
    u = np.zeros((N, N))
    v = np.zeros((N, N))

    # Broken planar wavefront initial condition (curls into a spiral around open tip)
    u[80:100, :100] = 1.0
    v[100:120, :100] = 0.5

    D_field = D_scar if use_scar else 1.0
    frames = []

    for t in range(steps):
        Lu = laplacian_9pt(u)
        du = D_field * Lu + (1.0 / eps) * u * (1.0 - u) * (u - (v + b) / a_val)
        dv = u - v
        u += dt * du
        v += dt * dv

        if use_scar:
            u[scar_mask] = 0.0
            v[scar_mask] = 0.0

        if record_every and t % record_every == 0:
            frames.append(u.copy())

    return u, v, frames


if __name__ == "__main__":
    # 1. Stable rotating spiral wave (also record frames for GIF)
    u_stable, _, frames = simulate(a_val=0.75, use_scar=False, steps=3500, record_every=70)

    # 2. Parameter-induced spiral-wave breakup (models ventricular fibrillation)
    u_breakup, _, _ = simulate(a_val=0.55, use_scar=False, steps=3500)

    # 3. Anatomical obstacle pinning around non-conducting scar tissue
    u_pinned, _, _ = simulate(a_val=0.75, use_scar=True, steps=4000)

    # Save 3-panel comparison figure
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), dpi=200)
    panels = [
        (u_stable, "Stable Spiral ($a = 0.75$)"),
        (u_breakup, "Spiral Breakup ($a = 0.55$)"),
        (u_pinned, "Obstacle Pinning ($D = 0$ Scar)"),
    ]

    for ax, (field, title) in zip(axes, panels):
        im = ax.imshow(
            field, cmap="inferno", origin="lower", vmin=0, vmax=1,
            extent=[0, N * dx, 0, N * dx]
        )
        ax.set_title(title, fontsize=11)
        ax.set_xlabel("$x$")
        ax.set_ylabel("$y$")

    # Outline the circular scar obstacle on panel 3
    scar_circle = plt.Circle((25.0, 21.0), 3.5, color="cyan", fill=False, lw=1.5, ls="--")
    axes[2].add_patch(scar_circle)

    fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.85, label="Excitation $u(x,y,t)$")
    plt.savefig("regime_comparison.png", bbox_inches="tight")
    plt.close()

    # Save animated GIF of the stable spiral wave
    fig, ax = plt.subplots(figsize=(4.5, 4.5), dpi=120)
    im = ax.imshow(frames[0], cmap="inferno", origin="lower", vmin=0, vmax=1)
    ax.set_title("2D Excitable Media Spiral Wave")
    ax.axis("off")

    def update(frame):
        im.set_array(frame)
        return [im]

    anim = FuncAnimation(fig, update, frames=frames, interval=60, blit=True)
    anim.save("spiral_wave.gif", writer=PillowWriter(fps=15))
    plt.close()
    print("Saved regime_comparison.png and spiral_wave.gif")