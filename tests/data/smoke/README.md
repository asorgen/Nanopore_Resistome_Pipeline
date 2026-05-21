# Smoke-test dataset

`smoke_test.fastq.gz` contains 10,000 reads subsampled from the
**Zymo D6300 ZymoBIOMICS Microbial Community Standard** sequenced on a
GridION (R9.4.1 flow cells, even-distribution run).

## Source

**Dataset:** Zymo-GridION-EVEN-BB-SN  
**Project:** LomanLab/mockcommunity — Long-read mock community experiments  
**Repository:** https://github.com/LomanLab/mockcommunity  
**Original file:** `Zymo-GridION-EVEN-BB-SN.fq.gz` (hosted on CLIMB S3)  
**Licence:** CC0 (public domain)

## Composition

The Zymo D6300 standard contains 10 microbial species at even abundance:

| Species | Gram | Domain |
|---|---|---|
| *Listeria monocytogenes* | + | Bacteria |
| *Pseudomonas aeruginosa* | − | Bacteria |
| *Bacillus subtilis* | + | Bacteria |
| *Escherichia coli* | − | Bacteria |
| *Salmonella enterica* | − | Bacteria |
| *Lactobacillus fermentum* | + | Bacteria |
| *Enterococcus faecalis* | + | Bacteria |
| *Staphylococcus aureus* | + | Bacteria |
| *Saccharomyces cerevisiae* | — | Fungi |
| *Cryptococcus neoformans* | — | Fungi |

## Subsampling

```bash
module load seqtk/1.4
seqtk sample -s 42 Zymo-GridION-EVEN-BB-SN.fq.gz 10000 | gzip > smoke_test.fastq.gz
```
