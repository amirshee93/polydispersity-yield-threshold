from flow import FlowProject
import hoomd
import random
import math


CLUSTER_JOB_WALLTIME = 30  # hours
HOOMD_RUN_WALLTIME_LIMIT = CLUSTER_JOB_WALLTIME * 3600 - 1800  # stop 30 min early


def create_simulation(job):
    """
    Create HOOMD simulation for fully active 4-species mixture.

    Species:
        A, B : small-family particles
        C, D : large-family particles

    Zero-shear production uses this same simulation object,
    but without any box deformation.
    """

    cpu = hoomd.device.CPU()
    sim = hoomd.Simulation(device=cpu, seed=int(job.sp.seed))  # fig5_replicas: explicit per-replica seed

    # ============================================================
    # Neighbor list and Morse pair potential
    # ============================================================

    nl = hoomd.md.nlist.Cell(buffer=0.4)
    morse = hoomd.md.pair.Morse(nlist=nl, mode="shift")

    # ============================================================
    # Radii consistent with initialization code
    # ============================================================

    R0 = 0.5
    alpha = float(job.sp.alpha)
    beta = float(job.sp.beta)

    # Baseline small radius:
    #
    #   alpha R_S^3 + (1-alpha) (beta R_S)^3 = R0^3
    #
    R_S = R0 / (alpha + (1.0 - alpha) * beta**3) ** (1.0 / 3.0)

    # Four species radii
    R_A = R_S
    R_B = math.sqrt(2.0) * R_S
    R_C = beta * R_S
    R_D = math.sqrt(2.0) * beta * R_S

    # Diameters
    a1 = 2.0 * R_A   # A
    a2 = 2.0 * R_B   # B
    c1 = 2.0 * R_C   # C
    c2 = 2.0 * R_D   # D

    # Fixed reference diameter
    a0 = 2.0 * R0

    # ============================================================
    # Hydrodynamics / mobility
    # ============================================================

    eta = 1.0 / (3.0 * math.pi)

    # Reference mobility and friction
    mu_0 = 1.0 / (6.0 * math.pi * eta * R0)
    gamma_0 = 1.0 / mu_0

    # ============================================================
    # Morse potential
    # ============================================================

    alpha_morse = 0.01

    def morse_D0(r0):
        """
        Choose D0 so that U(r=0) = 1 for the shifted Morse form
        with cutoff at r0.
        """
        return 1.0 / (
            math.exp(2.0 * alpha_morse * r0)
            - 2.0 * math.exp(alpha_morse * r0)
            + 1.0
        )

    # Same-type pairs
    morse.params[("A", "A")] = dict(
        D0=morse_D0(a1), alpha=alpha_morse, r0=a1
    )
    morse.params[("B", "B")] = dict(
        D0=morse_D0(a2), alpha=alpha_morse, r0=a2
    )
    morse.params[("C", "C")] = dict(
        D0=morse_D0(c1), alpha=alpha_morse, r0=c1
    )
    morse.params[("D", "D")] = dict(
        D0=morse_D0(c2), alpha=alpha_morse, r0=c2
    )

    # Mixed-type pairs
    def set_cross(i, j, dij):
        morse.params[(i, j)] = dict(
            D0=morse_D0(dij), alpha=alpha_morse, r0=dij
        )

    set_cross("A", "B", 0.5 * (a1 + a2))
    set_cross("A", "C", 0.5 * (a1 + c1))
    set_cross("A", "D", 0.5 * (a1 + c2))
    set_cross("B", "C", 0.5 * (a2 + c1))
    set_cross("B", "D", 0.5 * (a2 + c2))
    set_cross("C", "D", 0.5 * (c1 + c2))

    # Cutoff distances equal to contact distances
    morse.r_cut[("A", "A")] = a1
    morse.r_cut[("B", "B")] = a2
    morse.r_cut[("C", "C")] = c1
    morse.r_cut[("D", "D")] = c2

    morse.r_cut[("A", "B")] = 0.5 * (a1 + a2)
    morse.r_cut[("A", "C")] = 0.5 * (a1 + c1)
    morse.r_cut[("A", "D")] = 0.5 * (a1 + c2)
    morse.r_cut[("B", "C")] = 0.5 * (a2 + c1)
    morse.r_cut[("B", "D")] = 0.5 * (a2 + c2)
    morse.r_cut[("C", "D")] = 0.5 * (c1 + c2)

    # ============================================================
    # Active forces
    # ============================================================

    Pe = float(job.sp.Pe)
    kT = float(job.sp.kT)

    # Translational diffusivity at reference scale:
    #
    #   D_t = mu_0 kT
    #
    # Rotational diffusivity:
    #
    #   D_r = 3 D_t / a0^2
    #
    Dr = 3.0 * mu_0 * kT / (a0 ** 2)

    # Active velocity scale
    v_active = Pe * a0 * Dr

    # Type A
    active1 = hoomd.md.force.Active(filter=hoomd.filter.Type(["A"]))
    active1.active_force["A"] = (v_active, 0.0, 0.0)
    active1.active_torque["A"] = (0.0, 0.0, 0.0)

    rotation_updater1 = active1.create_diffusion_updater(
        trigger=1,
        rotational_diffusion=Dr
    )
    sim.operations += rotation_updater1

    # Type B
    active2 = hoomd.md.force.Active(filter=hoomd.filter.Type(["B"]))
    active2.active_force["B"] = (v_active, 0.0, 0.0)
    active2.active_torque["B"] = (0.0, 0.0, 0.0)

    rotation_updater2 = active2.create_diffusion_updater(
        trigger=1,
        rotational_diffusion=Dr
    )
    sim.operations += rotation_updater2

    # Type C
    active3 = hoomd.md.force.Active(filter=hoomd.filter.Type(["C"]))
    active3.active_force["C"] = (v_active, 0.0, 0.0)
    active3.active_torque["C"] = (0.0, 0.0, 0.0)

    rotation_updater3 = active3.create_diffusion_updater(
        trigger=1,
        rotational_diffusion=Dr
    )
    sim.operations += rotation_updater3

    # Type D
    active4 = hoomd.md.force.Active(filter=hoomd.filter.Type(["D"]))
    active4.active_force["D"] = (v_active, 0.0, 0.0)
    active4.active_torque["D"] = (0.0, 0.0, 0.0)

    rotation_updater4 = active4.create_diffusion_updater(
        trigger=1,
        rotational_diffusion=Dr
    )
    sim.operations += rotation_updater4

    # ============================================================
    # Brownian dynamics
    # ============================================================

    bd = hoomd.md.methods.Brownian(
        filter=hoomd.filter.All(),
        kT=kT
    )

    # Size-independent friction
    bd.gamma["A"] = gamma_0
    bd.gamma["B"] = gamma_0
    bd.gamma["C"] = gamma_0
    bd.gamma["D"] = gamma_0

    # ============================================================
    # Integrator
    # ============================================================

    integrator = hoomd.md.Integrator(dt=float(job.sp.dt))

    integrator.forces.append(morse)

    integrator.forces.append(active1)
    integrator.forces.append(active2)
    integrator.forces.append(active3)
    integrator.forces.append(active4)

    integrator.methods.append(bd)

    sim.operations.integrator = integrator

    return sim


class Project(FlowProject):
    pass


# ============================================================
# Equilibration
# ============================================================

@Project.pre.true("initialized")
@Project.post.true("equilibrated")
@Project.operation(directives={"memory": "64g", "walltime": CLUSTER_JOB_WALLTIME})
def equilibrate(job):
    """
    Equilibrate the initial configuration before zero-shear production.
    """

    sim = create_simulation(job)

    sim.create_state_from_gsd(
        filename=job.fn("initial.gsd")
    )

    # Equilibration for time 1000
    sim.run(int(10000.0 / float(job.sp.dt)))

    hoomd.write.GSD.write(
        state=sim.state,
        mode="xb",
        filename=job.fn("equilibrium.gsd")
    )

    job.document["equilibrated"] = True
    job.document["equil_step"] = int(sim.timestep)


# ============================================================
# Zero-shear production
# ============================================================

@Project.pre.true("equilibrated")
@Project.pre(lambda job: job.sp.get("run_type", "zero_shear") == "zero_shear")
@Project.post(
    lambda job: "equil_step" in job.document
    and job.document.get("timestep", 0) - job.document["equil_step"]
    >= job.document["totalsteps"]
)
@Project.operation(directives={"memory": "64g", "walltime": CLUSTER_JOB_WALLTIME})
def zero_shear(job):
    """
    Zero-shear production simulation.

    Important:
        No BoxResize.
        No shear ramp.
        No Lees-Edwards deformation.
        The box remains fixed with xy = 0.
    """

    end_step = int(job.document["equil_step"] + job.document["totalsteps"])

    sim = create_simulation(job)

    if job.isfile("restart.gsd"):
        sim.create_state_from_gsd(
            filename=job.fn("restart.gsd")
        )
    else:
        sim.create_state_from_gsd(
            filename=job.fn("equilibrium.gsd")
        )

    # ============================================================
    # Thermodynamic logger
    # ============================================================

    thermo_properties = hoomd.md.compute.ThermodynamicQuantities(
        filter=hoomd.filter.All()
    )

    sim.operations.computes.append(thermo_properties)

    logger_h5 = hoomd.logging.Logger(
        categories=["scalar", "sequence"]
    )

    logger_h5.add(
        sim,
        quantities=["timestep", "walltime"]
    )

    logger_h5.add(
        thermo_properties,
        quantities=["pressure_tensor"]
    )

    h5_period = max(
        1,
        int(job.document["totalsteps"] / 10000)
    )

    hdf5_writer = hoomd.write.HDF5Log(
        trigger=hoomd.trigger.Periodic(h5_period),
        filename=job.fn("stresslog.h5"),
        mode="a",
        logger=logger_h5,
    )

    sim.operations.writers.append(hdf5_writer)

    # ============================================================
    # Trajectory writer
    # ============================================================


    logger_gsd = hoomd.logging.Logger()

    # Smooth trajectory:
    # dt = 0.01, so gsd_period = 1000 saves every 10 simulation-time units.
    gsd_period = 1000

    # Write the starting frame only if trajectory.gsd does not already exist.
    # This keeps restart behavior safe.
    if not job.isfile("trajectory.gsd"):
        hoomd.write.GSD.write(
            state=sim.state,
            mode="wb",
            filename=job.fn("trajectory.gsd")
        )

    gsd_writer = hoomd.write.GSD(
        filename=job.fn("trajectory.gsd"),
        trigger=hoomd.trigger.Periodic(gsd_period),
        mode="ab",
        filter=hoomd.filter.All(),
        logger=logger_gsd,
        # Include "momentum" so per-frame image flags are written.
        # Without it, particles/image stays frozen at frame 0 and
        # displacement unwrapping (MSD, etc.) is corrupted once a
        # particle crosses a periodic boundary.
        dynamic=["property", "momentum"],
    )

    sim.operations.writers.append(gsd_writer)

    # ============================================================
    # Run with restart support
    # ============================================================

    try:
        while sim.timestep < end_step:

            sim.run(
                min(
                    1_000_000,
                    end_step - sim.timestep
                )
            )

            if (
                sim.device.communicator.walltime + sim.walltime
                >= HOOMD_RUN_WALLTIME_LIMIT
            ):
                break

    finally:
        hoomd.write.GSD.write(
            state=sim.state,
            mode="wb",
            filename=job.fn("restart.gsd")
        )

    job.document["timestep"] = int(sim.timestep)


if __name__ == "__main__":
    Project().main()