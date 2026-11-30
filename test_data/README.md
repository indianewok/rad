# RAD smoke test

Simulated scTagger long-reads: 98,873 reads, 50 true cells.

Data source: Ebrahimi G, Orabi B, Robinson M, Chauve C, Flannigan R, Hach F.
*Fast and accurate matching of cellular barcodes across short-reads and long-reads
of single-cell RNA-seq experiments.* iScience 25(7):104530 (2022).
DOI: [10.1016/j.isci.2022.104530](https://doi.org/10.1016/j.isci.2022.104530).
Tool: [vpc-ccg/scTagger](https://github.com/vpc-ccg/scTagger).

## Get the data

```bash
curl -L -o test.fq.gz \
  https://github.com/indianewok/rad/releases/download/test-data-v1/shuffled_S_lr_synth.fq.gz
```

True cell barcodes are in each read header: `@<16bp_barcode>-<counter>`.

## Scan for cells against the 10x catalog

```bash
./rad scan-wl -i test.fq.gz -p CTACACGACGCTCTTCCGATCT -n 16 -w 10x_3v3 -o sw -t 1
```
The default fuzzy scan selects 318 candidates, including all 50 simulated
cells. It uses the aligned primer boundary to place the barcode window when
the primer contains insertions or deletions. With exact primer matching
(`-e 0`), this dataset has enough support to recover exactly the 50 cells:

```bash
./rad scan-wl -i test.fq.gz -p CTACACGACGCTCTTCCGATCT -n 16 -w 10x_3v3 -e 0 -o sw_exact -t 1
```

Writes `sw.txt` (the detected whitelist — high-confidence barcodes, one per line) and
`sw.csv` (per-barcode stats). Feed `sw.txt` (not `sw.csv`) to `demux -c`.

## demux against the scan-wl whitelist

```bash
./rad demux -l sctagger -q test.fq.gz -d out_scanwl -k 10x_3v3 -c sw.txt -t 1
```
One-shot equivalent with the default fuzzy scan:

```bash
./rad demux -l sctagger -q test.fq.gz -d out_auto -A -t 1
```

Use `-c sw_exact.txt` in the two-step run or `--scan-max-error 0` in the
one-step run to use the exact-primer whitelist. The scan tolerance does not
change the adapter alignment used during demultiplexing. In either form,
`10x_3v3` remains the global catalog. Exact global barcodes absent from the
called whitelist are filtered instead of being corrected into another cell.

## demux (correction via 10x_3v3 only)

```bash
./rad demux -l sctagger -q test.fq.gz -d out_default -t 1
```
## demux (true_bcs = the 50 ground-truth cells)

```bash
gunzip -c test.fq.gz | awk 'NR%4==1{sub(/^@/,"");sub(/-.*/,"");print}' \
  | sort -u | (echo barcode; cat) > true_50.csv

./rad demux -l sctagger -q test.fq.gz -d out_true -k 10x_3v3 -c true_50.csv -t 1
```
## Expected outputs

These results use the release FASTQ, the `sctagger` layout and one thread.
Barcode agreement compares each serialized record's `CB:Z` tag to the cell
encoded in its read ID. Some input reads produce more than one FASTQ record.

| Whitelist route | Demultiplexed reads | FASTQ records | Barcode agreement |
| --- | ---: | ---: | ---: |
| Default fuzzy scan or automatic scan | 44,834 | 44,836 | 87.10% |
| Full catalog only | 39,258 | 39,260 | 73.86% |
| Exact primer scan | 53,089 | 53,092 | 99.92% |
| Known 50 cells | 53,089 | 53,092 | 99.92% |
