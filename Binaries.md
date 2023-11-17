Multiple binaries are generated at compilation. Here is a quick self-remainder on what they are doing and their future:

* benchmark: Outdated. Need an analysis to see if the code can be removed
* bqf: Main binary to build or query a kmer BQF
* ecoli_example: Load an ecoli and try to fill the filter with its kmers
* quicktests: ?
* random_uints: Test the behavious of the RSCQF on random 64-bits ints filling
* unit_tests: Unit tests