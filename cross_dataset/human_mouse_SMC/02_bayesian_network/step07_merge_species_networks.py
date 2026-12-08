"""Merge species-specific networks and export the network displayed in Fig. S3C."""
from pathlib import Path
import pandas as pd
import networkx as nx
HERE=Path(__file__).resolve().parent
def main():
    out=HERE/'results';pairs=pd.read_csv(out/'gene_pairs.csv')
    mapping=dict(zip(pairs.MOUSE_GENE_SYM,pairs.HUMAN_GENE_SYM));records={};graphs={}
    genes=sorted(pairs.HUMAN_GENE_SYM)
    for ds,key in [('GSE159677','human'),('GSE141031','mouse')]:
        table=pd.read_csv(out/ds/'tables/filtered_edges.csv')
        rec={}
        for row in table.to_dict('records'):
            a,b=row['from'],row['to']
            if key=='mouse':a,b=mapping[a],mapping[b]
            rec[a,b]=row
        g=nx.DiGraph();g.add_nodes_from(genes);g.add_edges_from(rec)
        records[key]=rec;graphs[key]=g
    union=set(records['human'])|set(records['mouse'])
    rows=[]
    for a,b in sorted(union):
        h=records['human'].get((a,b));m=records['mouse'].get((a,b))
        row=dict(source=a,target=b,category='Shared' if h and m else 'Human only' if h else 'Mouse only',
                 human_present=h is not None,mouse_present=m is not None,
                 human_strength=h['strength'] if h else None,human_direction=h['direction'] if h else None,
                 mouse_strength=m['strength'] if m else None,mouse_direction=m['direction'] if m else None,
                 reverse_direction_also_present=(b,a) in union)
        rows.append(row)
    edges = pd.DataFrame(
        rows,
        columns=[
            'source', 'target', 'category', 'human_present', 'mouse_present',
            'human_strength', 'human_direction', 'mouse_strength', 'mouse_direction',
            'reverse_direction_also_present',
        ],
    )
    edges.to_csv(out / 'merged_edges.csv', index=False)
    g=nx.DiGraph();g.add_nodes_from(genes);g.add_edges_from(union)
    regulators={'ATF3','FOS','NR4A1','OSR1','ID1','ID3'}
    roots=[v for v in genes if g.in_degree(v)==0 and g.out_degree(v)>0]
    regulatory=[v for v in roots if v in regulators]
    nodes=[]
    for v in genes:
        inc=g.in_degree(v);degree=g.out_degree(v)
        role='root' if v in roots else 'terminal' if inc>0 and degree==0 else 'isolated' if inc==degree==0 else 'intermediate'
        nodes.append(dict(gene=v,role=role,transcriptional_regulator=v in regulators,indegree=inc,outdegree=degree,
             all_root_outdegree_rank=1+sum(g.out_degree(w)>degree for w in roots) if v in roots else None,
             regulatory_root_outdegree_rank=1+sum(g.out_degree(w)>degree for w in regulatory) if v in regulatory else None,
             human_outdegree=graphs['human'].out_degree(v),mouse_outdegree=graphs['mouse'].out_degree(v),
             human_indegree=graphs['human'].in_degree(v),mouse_indegree=graphs['mouse'].in_degree(v)))
    nodes = pd.DataFrame(nodes)
    nodes.to_csv(out / 'node_degrees.csv', index=False)

    non_regulatory_roots = set(roots) - set(regulatory)
    is_displayed = (
        ~edges['source'].isin(non_regulatory_roots)
        & ~edges['target'].isin(non_regulatory_roots)
    )
    edges.loc[is_displayed].to_csv(out / 'displayed_edges.csv', index=False)
if __name__=='__main__':main()
