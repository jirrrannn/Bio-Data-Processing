# Bio-Data-Processing

## Load the data

Create or rebuild the SQLite database:

```bash
python load_data.py
```

This creates `cell_counts.db` in the repository root.

## Cell population frequencies

Display the total cell count and relative frequency of every population in
every sample:

```bash
python analysis.py
```

The output contains the columns `sample`, `total_count`, `population`, `count`,
and `percentage`. The same results are available in the SQLite
`cell_frequencies` view for use by later analyses or a dashboard.

## Tests

```bash
python -m unittest discover -v
```
