"""Check every output file's row count and selected pairs against an independent rank calculation."""
from pathlib import Path
import csv
import gzip
import itertools
import math
import statistics
import sys

out = Path(sys.argv[1])
def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream,delimiter="\t"))

def ranks(values):
    ordered=sorted(values)
    return [ordered.index(x)+(ordered.count(x)+1)/2 for x in values]

def check(d):
    tag=d["dataset"]
    n=int(d["n"])
    folder=out/"matrices"/tag
    with (folder/"abundance.tsv").open() as f:
        reader=csv.reader(f,delimiter="\t")
        header=next(reader)[1:]
        data={row[0]:list(map(float,row[1:])) for row in reader}
    assert len(header)==len(set(header))==n
    assert len(data)==int(d["genera"])
    with gzip.open(folder/"expression.tsv.gz","rt") as f:
        reader=csv.reader(f,delimiter="\t")
        assert next(reader)[2:]==header
        expression={}
        for j,row in enumerate(reader):
            if j==0 or row[0] in ("IL6","AIFM3","WNT2B"):
                expression[row[1]]=ranks(list(map(float,row[2:])))
        assert j+1==int(d["genes"])
    with gzip.open(out/"correlations"/(tag+".tsv.gz"),"rt") as f:
        columns=next(f).strip().split("\t")
        checks=hits=0
        for i,line in enumerate(f):
            fields=line.split("\t")
            assert len(fields)==len(columns)
            hits+=float(fields[6])<.05
            if fields[1] not in expression or fields[3] not in ("Faecalibacterium","Hungatella","Parabacteroides",next(iter(data))):
                continue
            x=expression[fields[1]]
            y=ranks(data[fields[3]])
            r=statistics.correlation(x,y)
            assert abs(r-float(fields[4]))<1e-11,(tag,fields[:5],r)
            if n<=10 and checks==0:
                mid=(n+1)/2
                a=[int(2*(v-mid)) for v in x]
                b=[int(2*(v-mid)) for v in y]
                cutoff=abs(sum(u*v for u,v in zip(a,b)))
                tail=sum(abs(sum(u*v for u,v in zip(a,t)))>=cutoff for t in itertools.permutations(b))
                assert abs(tail/math.factorial(n)-float(fields[5]))<1e-11
            checks+=1
    assert i+1==int(d["pairs"]) and hits==int(d["hits"]) and checks>0
    print(tag,i+1,"rows,",checks,"correlations verified",flush=True)
for d in table(out/"overview.tsv"):
    check(d)
