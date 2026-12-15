"""Handle Kepler's alternate long-cadence Q4 filename without changing the estimator."""
import fetch
from fetch import SCR,BASE
import json,sys

class QuarterCodes(list):
    def index(self,value):
        # The FITS primary header for kplr010587105-2010009091648_llc.fits
        # records KEPLERID=10587105, QUARTER=4, MODULE=3, CHANNEL=6.
        # fetch.fetch verifies the target and QUARTER for every downloaded file.
        if value=="2010009091648":return 4
        return super().index(value)

def singled(kic):
    folder=fetch.folder(kic)
    folder.mkdir(exist_ok=True,parents=True)
    records=[fetch.fetch(kic,q,url,n) for q,url,n in fetch.filelist(kic,0)]
    assert all(r["quarter"]<=8 for r in records)
    p=folder/"early.json"
    p.with_suffix(".tmp").write_text(json.dumps(records,indent=2))
    p.with_suffix(".tmp").replace(p)

if __name__=="__main__":
    fetch.IDS=QuarterCodes(fetch.IDS)
    if "--single" in sys.argv:singled(int(sys.argv[sys.argv.index("--single")+1]))
    else:fetch.main("late" if "--late" in sys.argv else "early",False)
