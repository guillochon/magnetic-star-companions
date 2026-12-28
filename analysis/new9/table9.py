"""Orbit and single-star columns of the new stars, in the format of ../blind.csv. usage (in the work folder): table9.py <timing folder>"""
import sys, os; sys.path[:0] = ['v2', '.']
import pandas as pd
from blind import test
if __name__ == '__main__':
    A = __file__.replace('\\', '/').rsplit('/', 2)[0]+'/'; D = pd.DataFrame([test(f[:-4]) for f in os.listdir(sys.argv[1])]); c = pd.read_csv(A+'blind.csv', nrows=1).columns
    D.reindex(columns=c).to_csv(A+'new9/blind9.csv', index=False); print('eligible for the first test:', int((D.elig == True).sum()), 'of', len(D))
