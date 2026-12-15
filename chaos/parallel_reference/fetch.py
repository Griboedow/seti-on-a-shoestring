"""Cache compressed prefixes only. No payload reduction or signal inspection."""
from concurrent.futures import ThreadPoolExecutor
from read import archive, get, table, CHUNK

DATES = (58245, 58298)
FREQS = (327, 352)
CHUNKS = 4
NROWS = 256


def save(job):
    name, start = job
    row, _ = get(start, CHUNK)
    print(name, start, flush=True)
    return dict(member=name, **row)


if __name__ == '__main__':
    directory, members = archive()
    jobs = []
    for day in DATES:
        for freq in FREQS:
            name = f'B1937GPs/B1937GPs_{day}_{freq:.4f}.pb'
            jobs.extend((name, members[name].header_offset+j*CHUNK) for j in range(CHUNKS))
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(save, jobs))
    table('ranges.csv', [dict(member='central directory',**directory), *rows])
