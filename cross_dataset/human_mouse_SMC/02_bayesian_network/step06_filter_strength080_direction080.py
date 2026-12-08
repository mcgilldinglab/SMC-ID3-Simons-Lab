import argparse
import pandas as pd
TOL=1e-12
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('native_consensus_edges')
    parser.add_argument('output_csv')
    args=parser.parse_args()
    e=pd.read_csv(args.native_consensus_edges)
    e=e.loc[e.edge_type.eq('directed')].copy()
    s=d=0.8
    a=e.loc[e.strength + TOL >= s].query('direction >= @d - @TOL')
    a.to_csv(args.output_csv,index=False)
if __name__=='__main__':
    main()
