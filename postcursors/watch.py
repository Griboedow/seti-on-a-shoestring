"""Run one population test per locked split as soon as its input files are complete."""
import time
from fetch import stamp,ROOT
from project import OUT
from analyze import run
import pandas as pd
def main():
    s=pd.read_csv(ROOT/'selection.csv')
    for split in ['discovery','validation']:
        x=s[s.split==split]
        while True:
            pending=[name for name in x.tns_name if not (OUT/(name+'.npz')).exists()]
            if not pending:break
            print(stamp(),split,'pending',len(pending),flush=True)
            time.sleep(120)
        if not (ROOT/f'{split}_recovery.csv').exists():
            run(split)
        print(stamp(),split,'complete',flush=True)
if __name__=='__main__':main()

