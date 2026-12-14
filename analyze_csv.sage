from sage.features.latte import Latte_count, Latte_integrate
from matplotlib.pyplot import figure
from sage.graphs.connectivity import connected_components_subgraphs
from numpy import concatenate as sumarr
import csv

import os 
if "flow_meanders.sage.py" in os.listdir():
    if "fm.py" in os.listdir():
        os.remove("fm.py")
    os.rename("flow_meanders.sage.py", "fm.py")
import fm

def params_global():
    params_global = ["No.", "type", "top_comp", "bottom_comp", "num_pieces", "cycles", "paths", "points", "index", "signature",
        "dimension", "covolume", "rel_volume", "rel_nvolume", "volume", "nvolume", "latpts", "ehrhart", "fvector", ]
    return params_global

"""
Returns meander and flow meander polytope data 
for all pairs of compositions whose weight is 
the same and within the interval [low,high] in a .csv file.
Parameters:
vecs:       Can be a single vector or a list of vectors. 
            If it is a single vector, we truncate the right side 
            to make it the appropriate size for every n.
low,high:   Bounds for the size of the compositions.
progbar:    An optional parameter that tells the method to 
            print an update after a certain number of 
            composition pairs have been processed. Default is
            1000; if you do not want to see the progress bar, 
            set progbar=0 or progbar=False.
"""
def makecsv_allcomps(low, high, vecs, progbar=1000):
    params = params_global()
    counter = 1
    total_pairs = sum([binomial(2^(i-1), 2) for i in range(low, high+1)])
    if isinstance(vecs, tuple):
        vecs = [tuple(vecs[:i]) for i in range(low, high+1)]

    with open("All_Composition_Pairs_with_Weights_" + str(low) + "-" + str(high) + ".csv", 'w') as csvf:
        writer = csv.DictWriter(csvf, fieldnames=params, delimiter=";")
        writer.writeheader()
        for n in range(low, high+1):
            vec = vecs[n-low]
            comps = list(Compositions(n))
            for i in range(len(comps)):
                for j in range(i, len(comps)):
                    data = fm.fm_datadict(list(comps[i]), list(comps[j]), vec)
                    data["No."] = counter 
                    counter += 1
                    writer.writerow(data)
                    if progbar and counter % progbar == 0:
                        print(counter, "/", total_pairs, "done")

"""
Returns meander and flow meander polytope data 
for all compositions of weight n over (n), where
n is within the interval [low,high], in a .csv file.
Check docstring for csv_allcomps for parameters.
"""
def makecsv_ncomps(low, high, vecs, progbar=1000):
    params = params_global()
    counter = 1
    total_pairs = sum([2^(i-1) for i in range(low, high+1)])
    if isinstance(vecs, tuple):
        vecs = [tuple(vecs[:i]) for i in range(low, high+1)]

    with open("All_Compositions_Over_(n)_with_Weights_" + str(low) + "-" + str(high) + ".csv", 'w') as csvf:
        writer = csv.DictWriter(csvf, fieldnames=params, delimiter=";")
        writer.writeheader()
        for n in range(low, high+1):
            vec = vecs[n-low]
            comps = list(Compositions(n))
            for i in range(len(comps)):
                data = fm.fm_datadict(list(comps[i]), [n], vec)
                data["No."] = counter 
                data["type"] = 'P' if all([comps[i][j] >= comps[i][j+1] for j in range(len(comps[i])-1)]) else 'C'
                counter += 1
                writer.writerow(data)
                if progbar and counter % progbar == 0:
                    print(counter, "/", total_pairs, "done")

"""
Returns meander and flow meander polytope data 
for all compositions of weight n over (1^n), where
n is within the interval [low,high], in a .csv file.
Check docstring for csv_allcomps for parameters.
"""
def makecsv_onescomps(low, high, vecs, progbar=1000):
    params = params_global()
    counter = 1
    total_pairs = sum([2^(i-1) for i in range(low, high+1)])
    if isinstance(vecs, tuple):
        vecs = [tuple(vecs[:i]) for i in range(low, high+1)]

    with open("All_Compositions_Over_(1^n)_with_Weights_" + str(low) + "-" + str(high) + ".csv", 'w') as csvf:
        writer = csv.DictWriter(csvf, fieldnames=params, delimiter=";")
        writer.writeheader()
        for n in range(low, high+1):
            vec = vecs[n-low]
            comps = list(Compositions(n))
            for i in range(len(comps)):
                data = fm.fm_datadict(list(comps[i]), [1]*n, vec)
                data["No."] = counter 
                data["type"] = 'P' if all([comps[i][j] >= comps[i][j+1] for j in range(len(comps[i])-1)]) else 'C'
                counter += 1
                writer.writerow(data)
                if progbar and counter % progbar == 0:
                    print(counter, "/", total_pairs, "done")

def get_matches(csvfpath, param1, param2):
    filename = "_".join(["matches", param1, param2, ".txt"])
    out = open(filename, "a")
    with open(csvfpath) as csvf:
        reader = csv.DictReader(csvf, delimiter=";")
        for row in reader:
            if row[param1] == row[param2]:
                print(row["top_comp"], "//", row["bottom_comp"], "\n", param1, row[param1], "\n", param2, row[param2], "\n", file=out)
    out.close()

"""
Returns all possible values of some param over 
all meander with compositions of weight n.
vec=False sets (1,0,...,0) as capacity vector. 
verbose=True returns all composition pairs that
result in a given value in the scope.
Modes: 
    all: every composition pair
    ones: every composition over (1^n)
    n: every composition over (n)
"""
def get_param_scope(param, n, vec=False, mode="all", verbose=False, progbar=1000):
    counter = 0
    pairs = []
    comps = [list(c) for c in Compositions(n)]
    if mode == "all":
        pairs = list(Combinations(comps, 2)) + [[comp, comp] for comp in comps]
    elif mode == "ones":
        pairs = [[comp, [1]*n] for comp in comps]
    elif mode == "n":
        pairs = [[comp, [n]] for comp in comps]
    total_pairs = len(pairs)

    scope = dict()
    for pair in pairs:
        res = 0
        if param == "latpts":
            res = fm.latpts(pair[0], pair[1], vec)
        elif param == "rnvolume":
            res = fm.rnvolume(pair[0], pair[1], vec)
        elif param == "covolume":
            res = fm.covolume(pair[0], pair[1], root=False)
        else:
            if not vec:
                vec = tuple([1] + [0]*(sum(L1)-2))
            data = fm_datadict(pair[0], pair[1], vec)
            res = data[param]

        if res not in scope.keys():
            scope[res] = []
        scope[res].append(pair)

        counter += 1
        if counter % progbar == 0:
            print(counter, '/', total_pairs, "done")

    if not verbose:
        return sorted(list(scope.keys()))
    return scope

def get_param_scopes(param, low, high, vecs, mode="all", verbose=False, progbar=1000):
    scopes = {i:[] for i in range(low, high+1)}
    for n in range(low, high+1):
        scopes[n] = get_param_scope(param, n, vecs, mode, verbose, progbar)
    return scopes

for param in ["latpts", "rnvolume", "covolume"]:
    scope = get_param_scope(param, 6, verbose=True)
    keys = list(scope.keys())
    keys.sort()
    print(param, keys)
# for k in keys:
#     print(k)
#     print(*scope[k], sep="\n")
#     print()