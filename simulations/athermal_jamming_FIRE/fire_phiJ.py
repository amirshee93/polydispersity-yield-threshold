# Athermal phi_J by FIRE minimization + bisection on packing fraction (read-only on project files)
import signac,hoomd,gsd.hoomd,numpy as np,os,sys,json,math
task=int(sys.argv[1]); out=sys.argv[2]
L=[l.split() for l in open("fire_jobs.txt")]
proj,jid,tag=L[task]
pr=signac.get_project(os.path.expanduser(proj)); j=pr.open_job(id=jid); sp=j.sp
a,b=float(sp.alpha),float(sp.beta)
RS=0.5/(a+(1-a)*b**3)**(1/3); rad={'A':RS,'B':2**.5*RS,'C':b*RS,'D':2**.5*b*RS}
f0=gsd.hoomd.open(j.fn("equilibrium.gsd"),"r")[0]
types=f0.particles.types; vol=sum(4/3*math.pi*rad[types[t]]**3 for t in f0.particles.typeid)
L0=f0.configuration.box[0]; phi_in=vol/L0**3
def energy_at(phi,pos0):
    s=hoomd.Simulation(device=hoomd.device.CPU(),seed=1)
    snap=gsd.hoomd.Frame(); snap.particles.N=f0.particles.N; snap.particles.types=types; snap.particles.typeid=f0.particles.typeid
    Lt=(vol/phi)**(1/3); snap.configuration.box=[Lt,Lt,Lt,0,0,0]; snap.particles.position=pos0*(Lt/L0)
    s.create_state_from_snapshot(snap)
    nl=hoomd.md.nlist.Cell(buffer=0.3)
    # harmonic contact repulsion: same leading form as the truncated Morse with kappa->0, U=eps(1-r/r0)^2
    p=hoomd.md.pair.Table(nlist=nl) if False else None
    m=hoomd.md.pair.Morse(nlist=nl,mode="shift"); ka=0.01
    for i,ti in enumerate(types):
        for tj in types[i:]:
            r0=rad[ti]+rad[tj]; m.params[(ti,tj)]=dict(D0=1/(math.exp(2*ka*r0)-2*math.exp(ka*r0)+1),alpha=ka,r0=r0); m.r_cut[(ti,tj)]=r0
    fire=hoomd.md.minimize.FIRE(dt=0.05,force_tol=1e-12,angmom_tol=1e-2,energy_tol=1e-16,forces=[m],methods=[hoomd.md.methods.ConstantVolume(filter=hoomd.filter.All())])
    s.operations.integrator=fire
    th=hoomd.md.compute.ThermodynamicQuantities(filter=hoomd.filter.All()); s.operations.computes.append(th)
    n=0
    while not fire.converged and n<400:
        s.run(1000); n+=1
    U=th.potential_energy/f0.particles.N
    return U, n
pos=np.array(f0.particles.position)
lo,hi=0.58,0.76; res=[]
for it in range(13):
    mid=0.5*(lo+hi); U,n=energy_at(mid,pos); res.append((mid,U,n))
    if U>1e-14: hi=mid
    else: lo=mid
out_d=dict(proj=proj,id=jid,tag=tag,alpha=a,beta=b,phi_in=phi_in,phiJ=0.5*(lo+hi),lo=lo,hi=hi,steps=res)
json.dump(out_d,open(os.path.join(out,f"fire_{task:03d}.json"),"w"))
print(out_d["phiJ"])
