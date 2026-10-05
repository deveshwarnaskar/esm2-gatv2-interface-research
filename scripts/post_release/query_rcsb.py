import json
from urllib.request import Request, urlopen

def term(attr, op, value):
    return {"type":"terminal","service":"text","parameters":{"attribute":attr,"operator":op,"value":value}}

q = {
  "query": {"type":"group","logical_operator":"and","nodes":[
    term("rcsb_accession_info.initial_release_date", "greater_or_equal", "2024-06-01"),
    term("rcsb_accession_info.initial_release_date", "less_or_equal", "2025-06-01"),
    term("rcsb_entry_info.polymer_entity_count_protein", "equals", 2),
    term("exptl.method", "exact_match", "X-RAY DIFFRACTION"),
    term("rcsb_entry_info.resolution_combined", "less_or_equal", 3.0)
  ]},
  "return_type":"entry",
  "request_options":{"paginate":{"start":0,"rows":10000},"sort":[{"sort_by":"rcsb_accession_info.initial_release_date","direction":"asc"}]}
}
req=Request("https://search.rcsb.org/rcsbsearch/v2/query", data=json.dumps(q).encode(), headers={"Content-Type":"application/json"})
with urlopen(req, timeout=60) as response:
    x=json.load(response)
print(x.get("total_count"),len(x.get("result_set", [])))
with open("independent_sources/rcsb_search_2024-06_2025-06.json", "w") as f: json.dump({"query":q,"response":x},f)
