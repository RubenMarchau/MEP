## README
This repository benchmarks outbreak reconstruction tools using genomic data with within-host variation. It compares BadTrip, Juniper, Outbreaker, an own implementation, Phyloscanner, and SeqTrack across simulated and analyzed datasets. The results assess reconstruction accuracy, bottleneck size, graph structure, nucleotide diversity, and the effect of sequencing noise.

### What I compared
- Six reconstruction approaches: BadTrip, Juniper, Outbreaker, my own method, Phyloscanner, and SeqTrack.
- Simulated outbreak data and real genomic-data analyses.
- Reconstruction performance under different bottleneck sizes and levels of sequencing noise.

### Why
Within-host variation can reveal additional transmission information that standard outbreak reconstruction methods may overlook, so comparing these tools helps identify which approaches perform best under different biological and sequencing conditions.
