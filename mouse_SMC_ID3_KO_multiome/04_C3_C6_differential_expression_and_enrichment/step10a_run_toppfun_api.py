"""Map mouse genes to human Entrez IDs and call the ToppFun API."""
from pathlib import Path
import csv
import json
from urllib.parse import urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
INPUTS = ROOT / "input_data/mouse_SMC_ID3_KO_multiome/reference"
OUTPUT = HERE / "results/enrichment"
DEG = HERE / "results/DEG_results"
ENDPOINT = "https://toppgene.cchmc.org/API/enrich"
GO_BP = "GeneOntologyBiologicalProcess"
GO_CATEGORIES = {GO_BP, "GeneOntologyMolecularFunction"}
CATEGORIES = (GO_BP, "GeneOntologyMolecularFunction", "GeneOntologyCellularComponent", "Pathway")


def make_payload(entrez, cluster):
    """Use the default background and a 2,000-gene GO BP term-size limit for C3."""
    categories = [{"Type": category} for category in CATEGORIES]
    if cluster == "C3":
        go_bp = categories[0]
        go_bp.update(PValue=1.0, MaxResults=100000, MaxGenes=2000)
    return {"Genes": entrez, "Categories": categories}


class ToppGeneRedirects(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        target = urlsplit(newurl)
        if target.scheme != "https" or target.netloc != "toppgene.cchmc.org":
            raise RuntimeError("Unexpected ToppGene API redirect.")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def included_category(row):
    return row["Category"] in GO_CATEGORIES or (
        row["Category"] == "Pathway" and row["Source"] in {"Reactome Pathways", "WikiPathways"}
    )


def normalize(annotation, label):
    row = {key: value for key, value in annotation.items() if key != "Genes"}
    row["Genes"] = ";".join(str(gene.get("Symbol", "")) for gene in annotation.get("Genes", []))
    row["GeneEntrez"] = ";".join(str(gene.get("Entrez", "")) for gene in annotation.get("Genes", []))
    row["gene_set"] = label
    return row


def run():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    mapping_path = INPUTS / "S20_mouse_to_human_mapping.csv"
    with mapping_path.open(newline="") as stream:
        native = list(csv.DictReader(stream))
    opener = build_opener(ToppGeneRedirects())
    for cluster in ("C3", "C6"):
        label = f"{cluster}_up"
        source = DEG / f"{label}_genes.csv"
        with source.open(newline="") as stream:
            symbols = {line[0].strip() for line in csv.reader(stream) if line and line[0].strip()}
        chosen = [row for row in native if row["mouse_gene"] in symbols]
        if {row["mouse_gene"] for row in chosen} != symbols:
            raise ValueError(f"Mouse gene identifiers missing from the ortholog table in {label}")
        entrez = sorted({int(float(row["human_entrez"])) for row in chosen if row["human_entrez"]})
        if not entrez:
            raise ValueError(f"No human Entrez IDs for {label}.")
        payload = make_payload(entrez, cluster)
        request = Request(ENDPOINT, json.dumps(payload).encode(), method="POST",
                          headers={"Content-Type": "application/json", "Accept": "application/json"})
        with opener.open(request, timeout=110) as response:
            response_body = response.read()
        annotations = json.loads(response_body).get("Annotations", [])
        if not annotations:
            raise ValueError(f"No annotations returned for {label}")
        rows = [normalize(row, label) for row in annotations if included_category(row)]
        if not rows:
            raise ValueError(f"No rows from the requested annotation families for {label}")
        result = OUTPUT / f"{label}_complete_results.csv"
        with result.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    run()
