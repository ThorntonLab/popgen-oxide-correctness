import sys

results = dict()
for line in sys.stdin:
    ll = line.rstrip()
    ll = ll.split(' ')
    results[ll[0]] = ll[1]

seqlen = results["sequence_length"]
nsam = results["num_samples"]

results = {i: j for i, j in results.items(
) if i != "sequence_length" and i != "num_samples"}

for i, j in results.items():
    print(f"rust {seqlen} {nsam} {i} {j}")
