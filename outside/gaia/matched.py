"""Exploratory field subtraction after seeing a small double wave on the control."""
from compare import ROOT, np, pd, analyze, save

d = pd.read_csv(ROOT/"epochs.csv")
z = d[d.source=="photometry"].copy()
c = d[d.source=="neighbor"].copy()
offset = (z.t_g.to_numpy()[:,None]-c.t_g.to_numpy())*86400
a,b = np.where(abs(offset)<=120)
assert len(a)==len(set(a))==len(set(b))
save(dict(transit_id=z.transit_id.to_numpy()[a], neighbor_id=c.transit_id.to_numpy()[b],
          seconds_after=offset[a,b]),"matched")
rows=[]
for mode,star in [("binary",z.iloc[a]),("field",c.iloc[b]),("difference",z.iloc[a])]:
    star=star.copy()
    star["group"]=z.group.to_numpy()[a]
    if mode=="difference":
        star["g"]-=c.g.to_numpy()[b]
    row,_=analyze(mode,star,"g","group")
    rows.append(row)
save(rows,"matched_results")
