import json
import sqlite3
from psp_stats import correlation
import numpy as np
from tqdm.auto import tqdm
from tqdm.contrib.concurrent import process_map
import dill
import os
import datetime
import argparse
import matplotlib.pyplot as plt




parser = argparse.ArgumentParser(
                    prog='mc-validation',
                    description="Estimate the correlation n times for one protein of each length taken at random. Returns $\epsilon = q_{97.5} - q_{2.5}$, which is the 95% confidence interval's amplitude\nRun this script using uv: `uv run main.py [ARGS]`",
                    epilog='')

parser.add_argument('--database', default="./database.db", help=
    "The path toward the sqlite database.")
parser.add_argument('--pdbid', default=None, help=
    "A [pdbid][chain] to perform the validation on a specific entry of the database.")
parser.add_argument('--cost', type=str, default="CE", help=
    "The name of the cost function (as defined in the database).")
parser.add_argument('--n', type=int, default=100, help=
    "The number of time the correlation calculation is repeated. Higher means better estimation of the quatiles.")
parser.add_argument('--sample-size', type=int, default=10000, help=
    "The number of Monte Carlo samplings to estimate the correlation.")
parser.add_argument('--dmax', type=float, default="7.8", help=
    "The maximal distance (in Angstroms) for an order 1 contact to occur.")
parser.add_argument('--kmin', type=int, default="5", help=
    "The minimum sequence distance for a contact to count.")
parser.add_argument('--interaction-order', type=int, default="1", help=
    "The dimension of the lambda parameter in the cost function.")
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

def calculate_corr(id_, seq, gt, lua):
    corr =  correlation(
        seq,
        gt, 
        ("energy",lua), 
        lattice="tetrahedral",
        sample_size=sample_size, 
        method="enumerate" if len(seq) <= 15 else "pivot", 
        thermalization_factor=10, 
        autocorrelation_factor=10,
        pbar=False)
    return corr

def calculate(id_, seq, gt, lua):
    log(f"length {len(seq)}")
    c = list(paramap(lambda i:calculate_corr(id_,seq,gt,lua), list(range(args.n))))
    #c = [calculate_corr(id_,seq,gt,lua) for i in range(1000)]
    return [len(seq), np.quantile(c, 0.975) - np.quantile(c, 0.025)]


def main():
    log("Loading proteins' data ...", end=" ")
    if type(args.pdbid) == type(None):
        rows = get_dataset("""SELECT PDB.id, sequence, coords 
        FROM PDB INNER JOIN CalphaCoords
        ON PDB.id = CalphaCoords.id""")
    else:
        rows = get_dataset("""SELECT PDB.id, sequence, coords 
        FROM PDB INNER JOIN CalphaCoords
        ON PDB.id = CalphaCoords.id AND PDB.id == {}""".format(args.pdbid))
    log(f"done !")
    np.random.shuffle(rows)
    seq = []
    x = []
    for i in rows:
        if len(i[1]) not in seq and len(i[1]) > 15:
            seq.append(len(i[1]))
            x.append(i)
    x.sort(key=lambda x:len(x[1]))
    log("Instances selected: {}".format(", ".join([i[0] for i in x])))
    log("Calculating statistics ...")
    l = np.array(list(map(lambda x:calculate(*x, cost), x)))
    log("done !")
    plt.figure()
    plt.bar(list(map(str,l[:,0])), l[:,1])
    plt.xlabel("length")
    plt.ylabel("amplitude of 95% confidence interval")
    plt.show()
    
    

if __name__ == "__main__":
    main()
