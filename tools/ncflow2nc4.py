#!/usr/bin/env python3
# --------------------------------------------------------------------------- #
#    ncflow2nc4.py: converts a traffic engineering instance of NCFlow (a      #
#    topology and a traffic matrix) to the SMS++ netCDF format of MMCFBlock   #
#                                                                             #
#    The topology is a node-link .json (the toy ones of NCFlow) or a          #
#    Topology Zoo .graphml, read as NCFlow reads it: the graph made           #
#    directed, its largest strongly connected component, the nodes            #
#    renumbered from 0 and a capacity of 1000 on every arc. The traffic       #
#    matrix is the n x n array of the demands, pickled (the .pkl of NCFlow)   #
#    or in text (np.loadtxt). Each pair (i, j), i != j, with positive         #
#    demand D is a commodity, in the order of the rows of the matrix, with    #
#    deficit D at i and -D at j (origin positive, as in MMCFBlock); with      #
#    --by-origin the pairs with the same origin i are one commodity, with     #
#    deficit the sum of their demands at i (which gives the same max-min      #
#    fair rates with far fewer flow variables, since the arcs have no         #
#    individual capacity, and the same order of the pairs); the arcs          #
#    have cost 1 (the hop count), the mutual capacity of the topology (or     #
#    --capacity, as the uniform link capacity of Soroush and of Danna et      #
#    al.) and no individual capacity. With --list, a text file with one       #
#    line "h origin destination demand" per pair is also written.             #
#    The output is an eBlockFile whose Block_0 is the MMCFBlock [see          #
#    MMCFBlock::deserialize()].                                               #
#                                                                             #
#    Usage: ncflow2nc4.py [--capacity <c>] [--by-origin] [--list <txt>]       #
#                         <topology> <traffic matrix> <out.nc4>               #
#                                                                             #
#    Requires numpy, networkx and netCDF4.                                    #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #

import argparse
import json
import pickle

import networkx as nx
import numpy as np
from netCDF4 import Dataset
from networkx.readwrite import json_graph


def read_topology(path):
    """the directed graph of the topology, nodes 0 .. n - 1, as NCFlow"""
    if path.endswith('.json'):
        with open(path) as f:
            G = json_graph.node_link_graph(json.load(f))
        if set(G.nodes) != set(range(len(G))):
            raise ValueError(f'{path}: the nodes are not 0 .. n - 1')
        return G
    if path.endswith('.graphml'):
        F = nx.read_graphml(path).to_directed()
        if isinstance(F, nx.MultiDiGraph):
            F = nx.DiGraph(F)
        G = max((F.subgraph(c) for c in nx.strongly_connected_components(F)),
                key=len)
        G = nx.convert_node_labels_to_integers(G)
        for u, v in G.edges():
            G[u][v]['capacity'] = 1000.0
        return G
    raise ValueError(f'{path}: neither .json nor .graphml')


def read_matrix(path, n):
    """the n x n traffic matrix"""
    if path.endswith('.pkl'):
        with open(path, 'rb') as f:
            tm = np.asarray(pickle.load(f), dtype=float)
    else:
        tm = np.loadtxt(path)
    if tm.shape != (n, n):
        raise ValueError(f'{path}: {tm.shape} matrix for {n} nodes')
    return tm


def write(path, G, tm, cap, by_origin):
    """the eBlockFile of the MMCFBlock; returns the pairs"""
    n = len(G)
    arcs = sorted(G.edges())
    m = len(arcs)
    pairs = [(i, j, tm[i, j]) for i in range(n) for j in range(n)
             if i != j and tm[i, j] > 0]
    utot = np.array([cap if cap is not None else
                     float(G[u][v].get('capacity', 1000.0))
                     for u, v in arcs])
    # a commodity per pair, or per origin
    key = (lambda i, j: i) if by_origin else (lambda i, j: (i, j))
    index = {}
    for i, j, _ in pairs:
        index.setdefault(key(i, j), len(index))
    K = len(index)
    B = np.zeros((K, n))
    for i, j, d in pairs:
        k = index[key(i, j)]
        B[k, i] += d
        B[k, j] -= d
    with Dataset(path, 'w', format='NETCDF4') as f:
        f.setncattr('SMS++_file_type', np.int32(1))
        g = f.createGroup('Block_0')
        g.setncattr('type', 'MMCFBlock')
        g.createDimension('NNodes', n)
        g.createDimension('NArcs', m)
        g.createDimension('NComm', K)
        g.createDimension('NCnst', m)
        # node names start from 1
        g.createVariable('SN', 'u8', ('NArcs',))[:] = \
            np.array([u + 1 for u, _ in arcs], dtype=np.uint64)
        g.createVariable('EN', 'u8', ('NArcs',))[:] = \
            np.array([v + 1 for _, v in arcs], dtype=np.uint64)
        g.createVariable('Utot', 'f8', ('NArcs',))[:] = utot
        g.createVariable('U', 'f8', ('NComm', 'NArcs'), zlib=True)[:] = \
            np.full((K, m), np.inf)
        g.createVariable('B', 'f8', ('NComm', 'NNodes'),
                         zlib=True)[:] = B
        g.createVariable('C', 'f8', ('NComm', 'NArcs'), zlib=True)[:] = \
            np.ones((K, m))
    return pairs, K


def main():
    ap = argparse.ArgumentParser(description='NCFlow instance to the netCDF '
                                 'format of MMCFBlock')
    ap.add_argument('--capacity', type=float, default=None,
                    help='uniform capacity of the arcs (default: those of '
                    'the topology)')
    ap.add_argument('--by-origin', action='store_true',
                    help='one commodity per origin rather than per pair')
    ap.add_argument('--list', default=None,
                    help='text file of the pairs to write')
    ap.add_argument('topology')
    ap.add_argument('matrix')
    ap.add_argument('nc4')
    a = ap.parse_args()

    G = read_topology(a.topology)
    tm = read_matrix(a.matrix, len(G))
    pairs, K = write(a.nc4, G, tm, a.capacity, a.by_origin)
    if a.list:
        with open(a.list, 'w') as f:
            for h, (i, j, d) in enumerate(pairs):
                f.write(f'{h} {i} {j} {float(d)!r}\n')
    print(f'{a.nc4}: {len(G)} nodes, {G.number_of_edges()} arcs, '
          f'{len(pairs)} pairs, {K} commodities')


if __name__ == '__main__':
    main()
