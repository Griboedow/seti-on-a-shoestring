"""Recompute the original forecasts without replacing a published prediction or lock."""
import predict
import hashlib

def run():
    predict.verify()
    folder=predict.SCR/'replay'
    folder.mkdir(exist_ok=True)
    save,verify=predict.save,predict.verify
    seen=set()
    def compare(df,name):
        save(df,folder/name)
        body=(folder/name).read_bytes().replace(b'\r\n',b'\n')
        original=(predict.ROOT/name).read_bytes().replace(b'\r\n',b'\n')
        if body!=original:
            raise ValueError(f'Value or formatting change in {name}. Inspect scratch/replay.')
        seen.add(name)
        print(name,hashlib.sha256(body).hexdigest())
    # The archived first run used exclusive creation of lock.json.
    def validate_existing(create=False):
        assert create and seen=={'tess.csv','predictions.csv'}
        verify()
    predict.save,predict.verify=compare,validate_existing
    try:
        predict.run()
    finally:
        predict.save,predict.verify=save,verify

if __name__=='__main__': run()
