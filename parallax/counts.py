"""Count all DR4 flaring-star rows before and after the Gaia source join."""
from gaia import URL,requests,ROOT,time

def run():
    parts = []
    for suffix in ('',' JOIN gaiadr4.gaia_source AS g ON f.source_id=g.source_id'):
        q = ('SELECT COUNT(*) AS stars,SUM(f.num_flares) AS events FROM gaiadr4.vari_flaring_star AS f'+suffix)
        r = requests.post(URL,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=(20,180))
        r.raise_for_status()
        print(r.text[:200],flush=True)
        assert r.text.startswith('stars,')
        parts.append(r.text.splitlines()[1])
        time.sleep(2.)
    (ROOT/'catalogue.csv').write_text('sample,stars,events\nall,'+parts[0]+'\njoined,'+parts[1]+'\n',newline='\n')

if __name__ == '__main__':
    run()
