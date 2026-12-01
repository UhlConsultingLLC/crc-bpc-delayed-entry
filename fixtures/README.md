# Synthetic fixtures

Small, made-up datasets used only by the automated tests. They contain no real patients. Make them with a fixed random seed and say in a comment how they were generated.

- `synthetic_v1/`: 1,500 made-up patients shaped like the BPC CRC v2.0-public files, with the real file and column names. Made by `.venv\Scripts\python.exe -m crcbpc.synthetic` (seed 20261106); the generator is `python/src/crcbpc/synthetic.py`. Never edit these files by hand: change the generator and run it again. A test fails if the files and the generator disagree.
