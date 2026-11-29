"""Load ONLY the field P (the points) of data/alt_parametrisation/lift_k*.json; the stored spheres are discarded."""
import json, os
LIFT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, 'data', 'alt_parametrisation')
def load_P(k):
    with open(os.path.join(LIFT_DIR, f'lift_k{k}.json')) as f:
        d = json.load(f)
    P = d['P']
    del d
    return [tuple(int(x) for x in p) for p in P]
if __name__ == '__main__':
    for k in range(4, 9):
        P = load_P(k)
        print('k', k, 'n', len(P), 'd', len(P[0]))
        for p in P: print('   ', ' '.join(f'{x:8d}' for x in p))
