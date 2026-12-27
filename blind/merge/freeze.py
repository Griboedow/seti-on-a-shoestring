"""Write a digest for each stage only after its products exist."""
from archive import ROOT,sha256,sys,locked
FIRST="optical.adql optical.csv.gz catalog.csv.gz catalog_files.csv sample.csv train.csv.gz train_files.csv train_scans.csv.gz train_fits.csv.gz"
SECOND="forecast.sha256 test.csv.gz test_files.csv test_scans.csv.gz test_fits.csv.gz predictions.csv.gz trials.csv.gz scores.csv injections.csv"


def freeze(stage):
    if stage=="validation":locked("forecast.sha256")
    names=FIRST if stage=="forecast" else SECOND
    digests="".join(sha256((ROOT/f).read_bytes()).hexdigest()+"  "+f+"\n" for f in names.split())
    path=ROOT/(stage+".sha256")
    if path.exists():
        assert path.read_text()==digests,"Existing record differs from replay"
    else:
        path.write_text(digests)
    print(path.name,sha256(path.read_bytes()).hexdigest())


if __name__=="__main__":
    assert sys.argv[1] in ("forecast","validation")
    freeze(sys.argv[1])
