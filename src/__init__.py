"""
BWT/FM-index short-read mapper — implementación académica en Python puro.

Modules
-------
io_utils    : FASTA/FASTQ parsers
suffix_array: suffix array construction
bwt         : Burrows-Wheeler Transform
fm_index    : FM-index and backward search
mapper      : exact-match read mapper
naive       : brute-force reference mapper
simulator   : synthetic short-read generator
benchmark   : timing and memory measurement
metrics     : precision, recall, F1
utils       : shared helpers (reverse complement, etc.)
"""
