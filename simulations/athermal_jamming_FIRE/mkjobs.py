import signac,os
L=[]
pr=signac.get_project(os.path.expanduser("~/Jamming/Active_Mixtures/Fixed_Density"))
seen=set()
for j in sorted(pr.find_jobs({"phi":0.69,"N":1000,"shear":-6}),key=lambda j:j.id):
    sp=j.sp
    if abs(float(sp.Pe)-10)>1e-6: continue
    k=(round(float(sp.alpha),2),round(float(sp.beta),2))
    if k in seen or not j.isfile("equilibrium.gsd"): continue
    seen.add(k); L.append(f"~/Jamming/Active_Mixtures/Fixed_Density {j.id} Fig2")
pr=signac.get_project(os.path.expanduser("~/Jamming/Active_Mixtures/Fixed_PDI")); seen=set()
for j in sorted(pr.find_jobs(),key=lambda j:j.id):
    sp=j.sp
    if abs(float(sp.Pe)-10)>1e-6 or round(float(sp.phi),2)!=0.71: continue
    k=(round(float(sp.alpha),2),round(float(sp.beta),3))
    if k in seen or not j.isfile("equilibrium.gsd"): continue
    seen.add(k); L.append(f"~/Jamming/Active_Mixtures/Fixed_PDI {j.id} FixedPDI")
open("fire_jobs.txt","w").write("\n".join(L)+"\n"); print(len(L))
