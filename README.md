# ABI Sauce

A Streamlit app for Sanger sequencing reads: look at traces and trim them, check
reads against a reference, assemble each sample's reads, and annotate sequences
for GenBank.

## Install

With conda (or mamba):

```
conda env create -f environment.yml
conda activate abi-sauce
```

`environment.yml` installs Biopython, Plotly, pytest and Streamlit 1.68 or newer.

MAFFT is optional. With `mafft` on the PATH, aligning three or more reads with no
reference uses it; without it, the app uses its built-in aligner.

```
conda install -c conda-forge mafft
```

## Run

From the repository's folder:

```
streamlit run app.py
```

Then drop in `.ab1` traces, FASTA, GenBank or ApE files, or a `.zip` or folder of
them. Nothing is saved: reloading the page clears the session.

## Test

```
pytest
```

## Layout

- `app.py`: navigation, the rail of session tools, and adding files.
- `pages/`: Home, Sequence Viewer, Alignments and Assembly.
- `abi_sauce/`: parsing, trimming, alignment, assembly and session state.
- `abi_sauce/trace_viewer_frontend/`: the viewers' JavaScript and CSS. They are
  read when the app starts, so restart Streamlit after changing them.
