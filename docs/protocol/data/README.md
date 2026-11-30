# Example data of the protocol

Both files are synthetic: they were written to show the file formats and are not measurements.

- `animals_example.csv`: one McMaster count per animal (column `counts`), 30 animals; the counts of the herd example in the README. Used by `mcmaster-epg herd --file`.
- `samples_example.csv`: one row per sample with the columns `sample_id,counts,variant,species,matrix`; replicate readings are separated by `;`, an empty `species` selects the nominal method. Used by `mcmaster-epg batch`.
