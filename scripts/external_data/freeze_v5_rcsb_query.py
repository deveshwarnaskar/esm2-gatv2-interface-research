import json, urllib.request, hashlib
from pathlib import Path
root=Path('/home/dev/esm2-gatv2-interface-research')
out=root/'results/external_binder_source_v5_query_20261006'
out.mkdir(parents=True,exist_ok=True)
query={"query":{"type":"terminal","service":"full_text","parameters":{"value":"de novo designed binder"}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":1000},"results_content_type":["experimental"]}}
qraw=json.dumps(query,sort_keys=True,separators=(',',':')).encode()
req=urllib.request.Request('https://search.rcsb.org/rcsbsearch/v2/query',data=qraw,headers={'Content-Type':'application/json','User-Agent':'esm2-gatv2-interface-research-score-blind-audit/1.0'})
with urllib.request.urlopen(req,timeout=60) as h: raw=h.read()
resp=json.loads(raw); ids=[x['identifier'] for x in resp.get('result_set',[])]
freeze={'schema_version':1,'date':'2026-10-06','status':'V5_RCSB_QUERY_FROZEN_BEFORE_SOURCE_FILTER_OR_FAMILY_SCREEN','score_blind':True,'model_outputs_read':False,'novelty_claim':'NONE','endpoint':'https://search.rcsb.org/rcsbsearch/v2/query','query':query,'query_sha256':hashlib.sha256(qraw).hexdigest(),'raw_response_sha256':hashlib.sha256(raw).hexdigest(),'reported_total_count':resp.get('total_count'),'returned_identifiers':ids,'returned_count':len(ids),'guardrails':['Query population is frozen before project-family screening.','No case is added after family results are inspected.','Source-level eligibility uses only official structure metadata/coordinates, not model outputs.','Previously processed V1-V4 entries remain closed and are not reintroduced as new candidates.']}
(out/'query_freeze.json').write_text(json.dumps(freeze,indent=2,sort_keys=True))
(out/'raw_response.json').write_bytes(raw)
print(json.dumps({'total':resp.get('total_count'),'returned':len(ids),'query_sha256':freeze['query_sha256'],'raw_response_sha256':freeze['raw_response_sha256']},sort_keys=True));print(' '.join(ids))
