import signac
import numpy as np
import gsd.hoomd
import math


def init(job):
    """Initialize the GSD file for the given job (fully active 4-species mixture)."""
    frame = gsd.hoomd.Frame()

    # --- Basic parameters from state point ---
    N = int(job.sp.N)
    alpha = float(job.sp.alpha)   # fraction of small particles
    beta = float(job.sp.beta)     # size ratio R_L / R_S
    phi = float(job.sp.phi)

    frame.particles.N = N
    # All particles are active; A,B are small family, C,D large family (size-polydisperse)
    frame.particles.types = ["A", "B", "C", "D"]

    # === Number of particles per species ===
    # f_A = f_B = alpha/2, f_C = f_D = (1-alpha)/2
    n_A = int(round(alpha * N / 2.0))
    n_B = int(round(alpha * N / 2.0))
    n_C = int(round((1.0 - alpha) * N / 2.0))
    # Ensure the total is exactly N by assigning the remainder to D
    n_D = N - (n_A + n_B + n_C)

    assert n_A + n_B + n_C + n_D == N

    # === Radii: RA(alpha, beta) as in PDI code ===
    # Base scale R0 and "baseline" small radius R_S:
    #   alpha * R_S^3 + (1-alpha) * (beta R_S)^3 = R0^3
    R0 = 0.5
    R_S = R0 / (alpha + (1.0 - alpha) * beta**3)**(1.0 / 3.0)

    # Four species:
    R_A = R_S
    R_B = math.sqrt(2.0) * R_S
    R_C = beta * R_S
    R_D = math.sqrt(2.0) * beta * R_S

    def vol_sphere(R):
        return (4.0 / 3.0) * math.pi * R**3

    # Total occupied volume
    total_volume = (
        n_A * vol_sphere(R_A)
        + n_B * vol_sphere(R_B)
        + n_C * vol_sphere(R_C)
        + n_D * vol_sphere(R_D)
    )

    # Box length from packing fraction
    L = (total_volume / phi) ** (1.0 / 3.0)
    frame.configuration.box = [L, L, L, 0, 0, 0]

    # === Assign types and random positions ===
    typeid = (
        [0] * n_A +  # A
        [1] * n_B +  # B
        [2] * n_C +  # C
        [3] * n_D    # D
    )
    frame.particles.typeid = typeid

    frame.particles.position = np.random.uniform(
        low=-L / 2, high=L / 2, size=(N, 3)
    )

    # If you want HOOMD to use radii/diameters explicitly, you can store them like this:
    # radii = (
    #     [R_A] * n_A +
    #     [R_B] * n_B +
    #     [R_C] * n_C +
    #     [R_D] * n_D
    # )
    # frame.particles.diameter = 2.0 * np.array(radii, dtype=float)

    # === Write the initial configuration ===
    with gsd.hoomd.open(job.fn("initial.gsd"), "w") as traj:
        traj.append(frame)

    # === Bookkeeping ===
    job.document["initialized"] = True
    job.document["totalsteps"] = int(10 ** (-job.sp.shear + 1) / job.sp.dt)


if __name__ == "__main__":
    # Initialize the project
    project = signac.init_project()

    # (alpha, beta, PDI) triplets from your table
    alpha_beta_pdi = [
        # alpha, beta,   PDI
        (0.2, 1.908, 1.075),
        (0.3, 1.676, 1.075),
        (0.3, 1.952, 1.100),
        (0.4, 1.578, 1.075),
        (0.4, 1.787, 1.100),
        (0.4, 1.992, 1.125),
        (0.5, 1.434, 1.050),
        (0.5, 1.533, 1.075),
        (0.5, 1.709, 1.100),
        (0.5, 1.876, 1.125),
        (0.6, 1.394, 1.050),
        (0.6, 1.519, 1.075),
        (0.6, 1.680, 1.100),
        (0.6, 1.828, 1.125),
        (0.6, 1.969, 1.150),
        (0.7, 1.392, 1.050),
        (0.7, 1.532, 1.075),
        (0.7, 1.689, 1.100),
        (0.7, 1.831, 1.125),
        (0.7, 1.962, 1.150),
        (0.8, 1.431, 1.050),
        (0.8, 1.588, 1.075),
        (0.8, 1.753, 1.100),
        (0.8, 1.899, 1.125),
        (0.9, 1.754, 1.075),
        (0.9, 1.956, 1.100),
    ]

    for shearpower in np.arange(-6.0, -2.0 + 1.0, 1.0):
        shear = float(shearpower)  # e.g. -6, -5, -4, -3, -2
        for phi in np.arange(0.68, 0.71 + 0.01, 0.01):
            phi_val = float(phi)

            for alpha, beta, pdi in alpha_beta_pdi:
                for idx in range(5):  # number of independent replicas
                    sp = {
                        "shear": shear,
                        "kT": 10**(-4),
                        "phi": round(phi_val, 2),
                        "Pe": 10.0,
                        "N": 1000,
                        "dt": 0.01,
                        "alpha": float(alpha),   # small-particle fraction
                        "beta": float(beta),     # size ratio R_L/R_S
                        "PDI": float(pdi),       # stored for bookkeeping
                        "idx": idx,
                    }

                    job = project.open_job(sp).init()
                    try:
                        init(job)
                        print(f"Initialized job: {job}")
                    except Exception as e:
                        print(f"Failed to initialize job {job.id}: {e}")
