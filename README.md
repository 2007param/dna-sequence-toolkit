# Bioinformatics Tool

A Streamlit app for exploring short DNA sequences. It is an educational project.

**Live app:** https://blank-app2.streamlit.app (if it says it is asleep, click the button to wake it)

![Global alignment page showing two DNA sequences and their alignment score](screenshot.png)

## What it does

11 analysis tools:

- Nucleotide count, GC content and k-mer analysis
- Reverse complement, transcription and translation
- Gene finding (ATG to the next stop codon in the same reading frame)
- Hamming distance, sequence similarity, global alignment and local alignment

It can also:

- Upload FASTA files or fetch a record from NCBI by accession number
- Download analysis reports
- Show the interface in English, Spanish, French, German, Gujarati, Hindi, Chinese or Japanese

Built with Python, Streamlit, pandas, NumPy and Biopython.

## Run it yourself

```
pip install -r requirements.txt
streamlit run streamlit_app.py
```

Fetching from NCBI needs an `NCBI_EMAIL` setting (an environment variable or a Streamlit secret).

## Limits

- Results are for learning only, not for clinical use
- Up to 100,000 bases per sequence, and 2,000 per sequence for alignment
- Gene finding only checks the strand you enter, not its reverse complement
- The "Sequence Alignment" tool gives a rough similarity score. Use global or local alignment for an actual alignment
- The charts on the Interactive page use made-up demonstration data
