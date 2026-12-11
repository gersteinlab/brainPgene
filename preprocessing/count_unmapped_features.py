#!/usr/bin/env python3
"""Summarize the gene types of unmapped Liftoff features."""

from collections import Counter
import json
import pickle

import pandas as pd
import pyranges as pr


reference = pr.read_gtf("../gencode.v39lift37.annotation.gtf")
unmapped = pd.read_table("unmapped_features.txt", header=None).iloc[:, 0]
gene_types = {}
for gene in unmapped:
    types = set(reference[reference.gene_id == gene].gene_type)
    if len(types) == 1:
        gene_types[gene] = types.pop()

with open("gene.unmapping", "wb") as output:
    pickle.dump(gene_types, output)

with open("gene.unmapping.count", "w") as output:
    json.dump(Counter(gene_types.values()), output)
