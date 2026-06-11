import json
import sqlite3
from psp_stats import stats
import numpy as np
from tqdm.auto import tqdm
from tqdm.contrib.concurrent import process_map
import dill
import os
import datetime
import argparse


parser = argparse.ArgumentParser(
                    prog='main',
                    description='Run a batch of simulation over the whole dataset and store it in the database.\nRun this script using uv: `uv run main.py [ARGS]`',
                    epilog='Note that if you run your own personalized function, the dmax, kmin and interaction-order arguments might not be relevant.')

parser.add_argument('--database', default="./database.db", help=
    "The path toward the sqlite database.")
parser.add_argument('--cost', type=str, default="CE", help=
    "The name of the cost function (as defined in the database).")
parser.add_argument('--sample-size', type=int, default=10000, help=
    "The number of Monte Carlo samplings to estimate the correlation.")
parser.add_argument('--dmax', type=float, default="7.8", help=
    "The maximal distance (in Angstroms) for an order 1 contact to occur.")
parser.add_argument('--kmin', type=int, default="5", help=
    "The minimum sequence distance for a contact to count.")
parser.add_argument('--interaction-order', type=int, default="1", help=
    "The dimension of the lambda parameter in the cost function.")
parser.add_argument('--stamp', type=int, help=
    "A stamp added to all the statistics calculated with this batch.\nThis help descriminating between different batches. Default is a unique time stamp.")
parser.add_argument('-v', '--verbose',
                    action='store_true')  # on/off flag

args = parser.parse_args()

database = args.database
method = args.cost
dmax=args.dmax
kmin=args.kmin
lbd = [1./2**i for i in range(args.interaction_order)]
sample_size = args.sample_size

log = print if args.verbose else lambda x, *args, **kwargs:x


log("Loading the cost function ...", end=" ")
conn = sqlite3.connect(database)
c = conn.cursor()
c.execute(f"SELECT lua_code FROM CostFunctions WHERE CostFunctions.name = '{method}';")
cost = f"{c.fetchall()[0][0]}"
c.close()
log("done !")


tmp = "{" + ",".join(list(map(str,lbd))) + "}"
cost += f"\ndmax={dmax};\nkmin={kmin};\nlbd={tmp};"


def _apply(x):
    objects = dill.loads(x)
    f = objects.pop(0)
    return f(*objects)

def paramap(f, args, max_workers=None, chunksize=1):
    if type(max_workers) == type(None):
        max_workers = os.cpu_count()
    return process_map(_apply, [dill.dumps([f,i]) for i in args], max_workers=max_workers, chunksize=chunksize)

def get_dataset(request):
    conn = sqlite3.connect(database)
    c = conn.cursor()
    c.execute(request)
    rows = c.fetchall()
    c.close()
    for i in range(len(rows)):
        rows[i] = [rows[i][0], rows[i][1], np.array(json.loads(rows[i][2]))]
    return rows

def calculate(id_, seq, gt, stamp, lua):
    (corr, (min_e, avg_e, max_e), (min_r, avg_r, max_r), (min_e_r, max_e_r)) =  stats(
        seq,
        gt, 
        ("energy",lua), 
        lattice="tetrahedral",
        sample_size=sample_size, 
        method="enumerate" if len(seq) <= 15 else "pivot", 
        thermalization_factor=10, 
        autocorrelation_factor=10,
        pbar=False)
    return (id_, stamp, kmin, dmax, lbd, method, sample_size, min_r, avg_r, min_e_r, corr)

def save(l):
    conn = sqlite3.connect(database)
    c = conn.cursor()
    c.execute("""CREATE TABLE IF NOT EXISTS CalculatedStats (
        id TEXT NOT NULL,
        stamp TEXT NOT NULL,
        kmin INT,
        dmax DECIMAL,
        lambda TEXT,
        cost TEXT NOT NULL,
        sample_size INT NOT NULL,
        min_rmsd DECIMAL NOT NULL,
        avg_rmsd DECIMAL NOT NULL,
        min_cost_rmsd DECIMAL NOT NULL,
        correlation DECIMAL NOT NULL
    )""")
    for item in l:
        item = tuple(str(i) if type(i) != type(None) else "NULL" for i in item)
        c.execute(f"INSERT INTO CalculatedStats (id, stamp, kmin, dmax, lambda, cost, sample_size, min_rmsd, avg_rmsd, min_cost_rmsd, correlation) VALUES {item}")
    conn.commit()
    c.close()

def main():
    log("Loading proteins' data ...", end=" ")
    rows = get_dataset("""SELECT PDB.id, PDB.sequence, coords 
    FROM PDB INNER JOIN CalphaCoords
    ON PDB.id = CalphaCoords.id""")
    log(f"done !\n\n---")
    if args.verbose:
        log(f"{len(rows)} sequences loaded ({len(set([i[1] for i in rows]))} unique sequences):")
        for k in sorted(set([len(i[1]) for i in rows])):
            tmp = [i[1] for i in rows if len(i[1])==k]
            log(f"  {len(tmp)} sequences of length {k} ({len(set(tmp))} unique sequences)")
        log("---\n")
    np.random.shuffle(rows)
    stamp = args.stamp
    if type(stamp) == type(None):
        stamp = datetime.datetime.now()
    log("Calculating statistics ...")
    l = list(paramap(lambda x:calculate(*x, stamp, cost), rows))
    log("Saving everything in the database ...", end=" ")
    save(l)
    log("done !")
    

if __name__ == "__main__":
    main()
