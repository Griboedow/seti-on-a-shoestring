"""Conditional dynamical scale and ordinary-star comparison, no classification priors."""
from orbit import *
from blend import table
import re

URL="https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt"
HASH="1de2edeec17bb3346e0e4e70b999de5ee29947df38474e64cddb7cfacc164b7f"


def sequence():
    file=SCR/"dwarfs.txt"
    if not file.exists():
        r=SESSION.get(URL,timeout=(20,60))
        r.raise_for_status()
        assert SHA(r.content)==HASH
        file.write_bytes(r.content)
    assert SHA(file.read_bytes())==HASH
    rows=[]
    for line in file.read_text(encoding="latin-1").splitlines():
        if not re.match(r"^[FGKM]\d+(\.\d+)?V\s+\d",line):
            continue
        arr=line.split()
        assert len(arr)==32
        try:
            rows.append([float(arr[j]) for j in (30,13,22,23)])
        except ValueError:
            continue
    seq=pd.DataFrame(rows,columns=["mass","mg","mk","kw1"]).sort_values("mass")
    return seq.groupby("mass",as_index=False).mean()


def systems():
    attr={r["code"]:r for r in load("attributes.csv")}
    for r in load("c48_fits.csv"):
        if r["agis"]=="1" and r["mode"] in ("colour","5p","extended"):
            yield "C48",r["mode"]+"_"+("mean" if r["mean"]=="1" else "median"),num(r,"amplitude"),num(r,"p"),num(r,"parallax"),num(attr["C48"],"mass_gspphot")
    for r in load("solutions.csv"):
        if r["code"]=="C23" and r["table"]=="two_body_orbit":
            m1=num(next(row for row in load("solutions.csv") if row["code"]=="C23" and row["table"]=="masses"),"m1")
            yield "C23","NSS",num(r,"semi_major_axis"),num(r,"period"),num(r,"parallax"),m1


def main():
    seq=sequence()
    attr={r["code"]:r for r in load("attributes.csv")}
    stars={r["code"]:r for r in load("stellar.csv")}
    source=table()
    systems_out=[]
    for code,mode,alpha,period,parallax,m1 in systems():
        r=source.loc[code]
        prior=attr[code]
        obs=stars[code]
        f=(alpha/parallax)**3/(period/365.25)**2
        qfun=lambda m:brentq(lambda mm:mm**3/(m+mm)**2-f,0.,10.)
        mmin=qfun(m1)
        rel_a=((period/365.25)**2*(mmin+m1))**(1/3)
        mass_function=(f/m1)**(1/3)
        dm=10.-5*np.log10(parallax)
        gtot=num(obs,"phot_g_mean_mag")-dm-num(prior,"ag_gspphot")
        # Give all observed G light to the system. Compare a single empirical
        # secondary and a pair of identical dwarfs sharing its total mass.
        for n in (1,2):
            for dmag in (0.,.75,1.5):
                m2=np.linspace(n*seq.mass.min(),m1*n,5001)
                mg=np.interp(m2/n,seq.mass,seq.mg)+dmag-2.5*np.log10(n)
                beta=10.**(-.4*(mg-gtot))
                share=m2/(m1+m2)
                allowed=(beta<=.5)&(beta<share)
                a=(share-beta)*((m1+m2)*(period/365.25)**2)**(1/3)*parallax
                im=np.argmax(np.where(allowed,a,-np.inf))
                afit=a[im]
                systems_out.append(dict(code=code,mode=mode,n_secondary=n,dimmer_mag=dmag,
                                  mass_primary=m1,mass_dark=mmin,mass_at_0p7=qfun(.70),mass_at_1p0=qfun(1.),
                                  period=period,parallax=parallax,amplitude=alpha,a_ph_au=alpha/parallax,
                                  relative_a_dark=rel_a,amrf=mass_function,abs_G_total=gtot,
                                  max_mas=afit,best_secondary_mass=m2[im],fraction_G=beta[im],
                                  allows=int(afit>=alpha),w1_minus_w2=r.w1mpro-r.w2mpro,
                                  w2_minus_w3=r.w2mpro-r.w3mpro,w3_error=r.w3mpro_error,
                                  vt=KMS*np.hypot(num(obs,"pmra"),num(obs,"pmdec"))/parallax))
    save("mass_check.csv",systems_out)
    d=pd.DataFrame(systems_out)
    print(d[(d.n_secondary==1)&(d.dimmer_mag==0)][["code","mode","mass_primary","mass_dark","amrf","amplitude","max_mas","vt"]].round(4).to_string(index=False))


if __name__=="__main__":
    main()
