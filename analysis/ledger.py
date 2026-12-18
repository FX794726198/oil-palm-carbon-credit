"""Oil palm ledgers on DeDuCE v2.1 rows (net emissions incl. peat drainage), by attribution stratum:
well-attributed ('direct': quality index >= 0.6, 2001-2019), statistical (< 0.6, 2001-2019) and recent (2020-2023).
L0 = DeDuCE (52.28 Mg C/ha subtracted), L1 = root-corrected (41.0), L2 = carbon held by the landscape, by window.
DeDuCE subtracts area x stock x 44/12 per year of clearing, so the L2 correction of a row is area x (S - C_obs) x 44/12;
attributed loss = net + credit.
Outputs: results/ledger_rows.parquet, results/stocks_rows.npz (per-row carbon draws), results/ledgers_v2.csv, results/strata_v2.csv."""
import numpy as np, pandas as pd
import palm_carbon as F
from paths import DEDUCE, RES

C2 = 44 / 12 / 1e6; N = F.N
P = pd.read_parquet(DEDUCE + 'deduce_v21_oilpalm.parquet').copy()
P['crop'] = 'palm'; P['S'] = F.S_DEDUCE
P['stratum'] = np.where(P.year >= 2020, 'recent', np.where(P.q >= 0.6, 'direct', 'statistical'))
P['credit0'] = P.area * P.S * C2; P['loss'] = P.em + P.credit0; P['net0'] = P.em + P.peat
P['scope'] = 'palm'
WIN = ['w5', 'w20', 'rot', 'real']

# per-row carbon held by window (N draws)
X = P.reset_index(drop=True)
ST = {w: np.zeros((len(X), N)) for w in WIN}
for c, idx in X.groupby('country').groups.items():
    sub = X.loc[idx]
    v = F.window_vals(F.palm_curve(c, 'ens'), sub.year.values, 25)
    pos = [X.index.get_loc(i) for i in idx]
    for w in WIN: ST[w][pos] = v[w] if w == 'real' else np.repeat(v[w][None, :], len(sub), 0)

if __name__ == '__main__':
    np.savez_compressed(RES + 'stocks_rows.npz', **ST); X.to_parquet(RES + 'ledger_rows.parquet')

    def summ(mask, label, peat=True):
        x = X[mask]; base0 = (x.em + (x.peat if peat else 0)).sum(); rows = []
        base1 = base0 + (x.area * (x.S - 41.0) * C2).sum()
        rows.append(dict(set=label, peat=peat, ledger='L0', window='-', net=base0, lo=base0, hi=base0, chg0=0, chg1=np.nan))
        rows.append(dict(set=label, peat=peat, ledger='L1', window='-', net=base1, lo=base1, hi=base1, chg0=100 * (base1 / base0 - 1), chg1=0))
        for w in WIN:
            net = base0 + ((x.area.values * x.S.values)[:, None] * C2 - x.area.values[:, None] * ST[w][mask.values] * C2).sum(0)
            rows.append(dict(set=label, peat=peat, ledger='L2', window=w, net=np.median(net), lo=np.percentile(net, 5), hi=np.percentile(net, 95),
                             chg0=100 * np.median(net / base0 - 1), chg0_lo=100 * np.percentile(net / base0 - 1, 5), chg0_hi=100 * np.percentile(net / base0 - 1, 95),
                             chg1=100 * np.median(net / base1 - 1), chg1_lo=100 * np.percentile(net / base1 - 1, 5), chg1_hi=100 * np.percentile(net / base1 - 1, 95)))
        return rows
    R = []
    for st in ['all', 'direct', 'statistical', 'recent']:
        m = (X.scope == 'palm') & ((X.stratum == st) if st != 'all' else True)
        for peat in [True, False]: R += summ(m, f'palm:{st}', peat)
    for c in ['IDN', 'MYS']:
        for st in ['all', 'direct']:
            m = (X.scope == 'palm') & (X.iso == c) & ((X.stratum == st) if st != 'all' else True)
            R += summ(m, f'palm:{c}:{st}', True)
    L = pd.DataFrame(R); L.to_csv(RES + 'ledgers_v2.csv', index=False)

    # strata table
    T = X.copy(); T['key'] = 'palm'
    tab = T.groupby(['key', 'stratum']).agg(area=('area', 'sum'), net_excl=('em', 'sum'), peat=('peat', 'sum'), credit0=('credit0', 'sum'), loss=('loss', 'sum'))
    tab['iqi'] = T.groupby(['key', 'stratum']).apply(lambda g: (g.q * g.area).sum() / g.area.sum(), include_groups=False)
    tab['loss_MgC_ha'] = tab.loss / tab.area / C2; tab['area_share'] = tab.area / tab.groupby(level=0).area.transform('sum')
    tab.to_csv(RES + 'strata_v2.csv')
    # break-even stock (Mg C/ha) at which net emission (excl. peat) is zero
    be = T.groupby(['key', 'stratum']).apply(lambda g: g.loss.sum() / (g.area.sum() * C2), include_groups=False)
    beall = T.groupby('key').apply(lambda g: g.loss.sum() / (g.area.sum() * C2), include_groups=False)
    pd.set_option('display.width', 220)
    print(tab.round(3).to_string()); print('break-even stock (Mg C/ha):', beall.round(1).to_dict()); print(be.round(1).to_string())
    print(L[L.peat].round(1).to_string(index=False))
