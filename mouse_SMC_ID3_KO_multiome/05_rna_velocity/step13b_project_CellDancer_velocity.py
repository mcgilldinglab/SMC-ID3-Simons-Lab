#!/usr/bin/env python3
"""Project fitted CellDancer velocities on the embedding."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
import celldancer as cd
HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
def main():
    seed=int(os.environ.get('ID3_VELOCITY_PROJECTION_SEED','0'))
    if not 0<=seed<2**32:raise ValueError('Projection seed must be in [0, 2**32).')
    source=OUT/'CellDancer_estimation.csv'
    fitted=pd.read_csv(source)
    np.random.seed(seed)
    result=cd.compute_cell_velocity(cellDancer_df=fitted,
        projection_neighbor_choice='gene',expression_scale='power10',
        projection_neighbor_size=10,speed_up=(100,100))
    result.to_csv(OUT/'CellDancer_projected.csv',index=False)
if __name__=='__main__':main()
