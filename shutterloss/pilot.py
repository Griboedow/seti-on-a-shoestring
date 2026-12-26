"""Limited engineering check on the two pairs in hand at the archive interruption."""
import pandas as pd
from acquire import ROOT,SCRATCH,files
from contrast import run
from decisions import sensitivity

if __name__=='__main__':
    SCRATCH.mkdir(exist_ok=True)
    records = pd.DataFrame([files(key) for key in [(2515421,43),(4600989,42)]])
    f = ROOT/'pilot_files.csv'
    if f.exists():
        pd.testing.assert_frame_equal(records,pd.read_csv(f))
    else:
        assert (records.status=='ok').all()
        records.to_csv(f,index=False)
    run('pilot')
    sensitivity(['pilot'])
