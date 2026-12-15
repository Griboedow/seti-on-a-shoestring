"""Descriptive split suggested by inspection of the D6 comparison plot."""
from spectrum import *

def stats(a,base):
    v=within(a,6)
    blue=v.wave<=4.8
    ratio=v.mJy/base(v.wave)
    dust=pd.Series(addition(v.wave)/base(v.wave),index=v.index)
    return dict(nmid=int(blue.sum()),nred=int((~blue).sum()),mid=ratio[blue].median(),
               red=ratio[~blue].median(),contrast=ratio[~blue].median()/ratio[blue].median()-1.,
               model=(1+dust[~blue].median())/(1+dust[blue].median())-1.,
               injected=(ratio+dust)[~blue].median()/(ratio+dust)[blue].median()-1.)

def run():
    data_all=data()
    v=pool(data_all,6)
    rows=[]
    for bandwidth in [.045,.025,.075]:
        med=spectrum(v,6,bandwidth)
        t=data_all[(data_all.id==ID)&data_all.accepted&(data_all.det==6)].sort_values('mjd')
        for d in ['dr1','qr3']:
            rows.append(dict(id=ID,epoch=d,width=bandwidth,**stats(t[t.release==d],med)))
        for n,b in t.groupby((t.mjd.diff()>30).cumsum()):
            rows.append(dict(id=ID,epoch=f'visit{n+1}',width=bandwidth,**stats(b,med)))
        for name,b in v.groupby('id'):
            rows.append(dict(id=name,epoch='control',width=bandwidth,
                        **stats(b,spectrum(v[v.id!=name],6,bandwidth))))
    a=pd.DataFrame(rows)
    a.to_csv(ROOT/'edge.csv',index=False,float_format='%.11g',lineterminator='\n')
    print(a[(a.width==.045)&(a.id==ID)].round(4).to_string(index=False))
    for w,h in a[(a.id!=ID)&(a.nmid>=3)&(a.nred>=3)].groupby('width'):
        print('Width',w,len(h),'controls',h.contrast.describe().round(4).to_dict())
        print('Targets',a[(a.id==ID)&(a.width==w)].contrast.round(4).tolist())

if __name__=='__main__':run()
