import signac
import numpy as np
import gsd.hoomd
import math


def init(job):
    """
    Initialize the GSD file for a fully active 4-species mixture
    for zero-shear simulations.

    Species:
        A, B : small-particle family
        C, D : large-particle family

    Zero shear means:
        gamma_dot = 0
        no box deformation will be applied later in flow.py
    """

    frame = gsd.hoomd.Frame()

    # --- Basic parameters from state point ---
    N = int(job.sp.N)
    alpha = float(job.sp.alpha)   # fraction of small-particle family
    beta = float(job.sp.beta)     # size ratio R_L / R_S
    phi = float(job.sp.phi)

    frame.particles.N = N
    frame.particles.types = ["A", "B", "C", "D"]

    # ============================================================
    # Number of particles per species
    # ============================================================
    # f_A = f_B = alpha / 2
    # f_C = f_D = (1 - alpha) / 2

    n_A = int(round(alpha * N / 2.0))
    n_B = int(round(alpha * N / 2.0))
    n_C = int(round((1.0 - alpha) * N / 2.0))

    # Assign the remaining particles to D so that total is exactly N
    n_D = N - (n_A + n_B + n_C)

    if n_A < 0 or n_B < 0 or n_C < 0 or n_D < 0:
        raise ValueError(
            f"Invalid species counts: {n_A=}, {n_B=}, {n_C=}, {n_D=}"
        )

    assert n_A + n_B + n_C + n_D == N

    # ============================================================
    # Radii: same construction as your PDI model
    # ============================================================
    # Base reference radius
    R0 = 0.5

    # Baseline small radius R_S:
    #
    #   alpha * R_S^3 + (1 - alpha) * (beta R_S)^3 = R0^3
    #
    denom = alpha + (1.0 - alpha) * beta**3

    if denom <= 0:
        raise ValueError(
            f"Invalid denominator for R_S: {denom} for {alpha=}, {beta=}"
        )

    R_S = R0 / (denom ** (1.0 / 3.0))

    # Four species radii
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

    # Cubic box size from packing fraction
    L = (total_volume / phi) ** (1.0 / 3.0)

    frame.configuration.box = [L, L, L, 0, 0, 0]

    # ============================================================
    # Assign particle types
    # ============================================================

    typeid = (
        [0] * n_A +  # A
        [1] * n_B +  # B
        [2] * n_C +  # C
        [3] * n_D    # D
    )

    frame.particles.typeid = typeid

    # ============================================================
    # Random initial positions
    # ============================================================

    frame.particles.position = np.random.default_rng(int(job.sp.seed)).uniform(  # fig5_replicas: seeded
        low=-L / 2.0,
        high=L / 2.0,
        size=(N, 3)
    )

    # Store diameters explicitly
    radii = (
        [R_A] * n_A
        + [R_B] * n_B
        + [R_C] * n_C
        + [R_D] * n_D
    )

    frame.particles.diameter = 2.0 * np.array(radii, dtype=float)

    # ============================================================
    # Write initial configuration
    # ============================================================

    with gsd.hoomd.open(job.fn("initial.gsd"), "w") as traj:
        traj.append(frame)

    # ============================================================
    # Bookkeeping
    # ============================================================

    job.document["initialized"] = True

    # For zero shear, totalsteps is controlled by run_time, not shear rate.
    job.document["totalsteps"] = int(float(job.sp.run_time) / float(job.sp.dt))

    job.document["zero_shear"] = True
    job.document["gamma_dot"] = 0.0

    job.document["n_A"] = int(n_A)
    job.document["n_B"] = int(n_B)
    job.document["n_C"] = int(n_C)
    job.document["n_D"] = int(n_D)

    job.document["R_A"] = float(R_A)
    job.document["R_B"] = float(R_B)
    job.document["R_C"] = float(R_C)
    job.document["R_D"] = float(R_D)

    job.document["box_length"] = float(L)
    job.document["total_volume"] = float(total_volume)


if __name__ == "__main__":
    # fig5_replicas: states/seeds from params_fig5_replicas.csv (deterministic).
    import csv, sys as _s
    params = _s.argv[1] if len(_s.argv) > 1 else "params_fig5_replicas.csv"
    run_time = float(_s.argv[2]) if len(_s.argv) > 2 else 1.0e5
    project = signac.init_project()
    ids = []
    for row in csv.DictReader(open(params)):
        sp = {"run_type": "zero_shear", "gamma_dot": 0.0, "kT": 1.0e-4,
              "phi": round(float(row["phi"]), 2), "Pe": float(row["Pe"]),
              "N": int(row["N"]), "dt": 0.01, "alpha": float(row["alpha"]),
              "beta": float(row["beta"]), "idx": int(row["replica"]) + 1,
              "run_time": run_time, "seed": int(row["seed"])}
        job = project.open_job(sp)
        if not job.document.get("initialized"):
            job.init(); init(job)
        ids.append(job.id)
    open("job_ids.txt", "w").write("\n".join(ids) + "\n")
    print(f"{len(ids)} jobs -> job_ids.txt")

