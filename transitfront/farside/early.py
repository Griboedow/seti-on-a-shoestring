"""Freeze early I lags and passband predictions before reading any validation data."""
import pandas as pd
from model import ROOT, FMT, Trials, load


def main():
    rows = []
    for idx, (name, data) in enumerate(load('early')):
        row = dict(id=name, n=len(data.t), usable=False, trials=0)
        values = data.direct()
        if values:
            row.update(values)
            if min(values['z1'], values['z2']) >= 5:
                grid = Trials(data, values['phase'], values['w1'], values['w2'])
                row.update(usable=True, trials=len(grid.lag))
                best = grid.choose()
                if best:
                    row.update(best)
        rows.append(row)
        if idx % 200 == 0:
            print(idx+1, name, flush=True)
    table = pd.DataFrame(rows)
    order = table.dropna(subset=['score']).sort_values(['score', 'id'], ascending=[False, True])
    print(len(table), table.usable.sum(), (table.trials > 0).sum(), len(order))
    print(order.head(8).round(5).to_string(index=False))
    table.to_csv(ROOT/'early.csv', index=False, float_format=FMT)
    order.head(8).to_csv(ROOT/'predictions.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main()
