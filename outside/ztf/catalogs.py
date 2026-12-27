"""Small direct PSF catalog samples for the two closest encounters."""
from masks import parts,get,ThreadPoolExecutor,fits
from coverage import ROOT,SCR,POS,np,pd


def batches():
    images = pd.read_csv(ROOT/"images.csv")
    events = images[images.minutes.abs()<=15]
    for e in events.itertuples():
        d = images[(images.good)&(images.exptime==30)&(images.field==e.field)&
                   (images.ccdid==e.ccdid)&(images.qid==e.qid)&
                   (images.filtercode==e.filtercode)].copy()
        d["days"] = np.abs(d.mjd-e.mjd)
        d = d[d.days.between(1,90)].nsmallest(30,"days")
        yield e,list(d.itertuples())


def retrieve():
    jobs = []
    priority = set()
    for e,others in batches():
        priority.add(parts(e,"psfcat")[0])
        for t in [e,*others]:
            path,url,_ = parts(t,"psfcat")
            jobs.append((path,url,{}))
    jobs.sort(key=lambda j:j[0] not in priority)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(get,jobs))


if __name__=="__main__":
    retrieve()
