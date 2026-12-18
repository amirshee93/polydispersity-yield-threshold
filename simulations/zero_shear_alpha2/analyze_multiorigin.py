"""Group replica trajectories by state via signac and run alpha2_multiorigin (mean + SEM)."""
import os, sys, collections, signac, alpha2_multiorigin as am
out = sys.argv[1] if len(sys.argv) > 1 else "data/alpha2_multiorigin"
os.makedirs(out, exist_ok=True)
groups = collections.defaultdict(list)
for job in signac.get_project(os.path.dirname(os.path.abspath(__file__))):
    if job.isfile("trajectory.gsd"):
        sp = job.sp
        groups[(sp.phi, sp.Pe, sp.alpha, sp.beta)].append(job.fn("trajectory.gsd"))
for (phi, pe, a, b), files in sorted(groups.items()):
    tag = f"phi_{phi:.2f}_Pe_{pe:.1f}_alpha_{a:.2f}_beta_{b:.3f}"
    types, t, mean, sem, nrep, nomin = am.run(files, 10.0, 60, 5, 4, 30)
    with open(f"{out}/alpha2_curves_{tag}.csv", "w") as f:
        f.write("species,t,alpha2,alpha2_sem,n_replicas,n_origins_min\n")
        for ty, s in enumerate(types):
            for j in range(len(t)):
                if mean[ty, j] == mean[ty, j]:
                    f.write(f"{s},{t[j]:.6g},{mean[ty,j]:.8g},{sem[ty,j]:.8g},{nrep},{nomin[j]}\n")
    print(tag, "replicas:", nrep)
