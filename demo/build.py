import json, csv, os, sys
D=sys.argv[1]
t=open(D+'/template.html').read()
eng=open(D+'/engine.js').read()
gz=open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gzscan.js')).read()
k16=open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'kaiju16s', 'kaiju16s.js')).read()
rows=[l for l in open(sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'assets', 'primer_presets.tsv')) if l.strip() and not l.startswith('#')]
pres=[{k:x[k] for k in ('primer_set','marker','forward','reverse','amplicon_min','amplicon_max')} for x in csv.DictReader(rows,delimiter='\t') if x['primer_set']!='no_primers']
assert '/*ENGINE*/' in t and '/*PRESETS*/' in t and '/*K16*/' in t and '</script' not in eng and '</script' not in k16 and '/*GZSCAN*/' in t
t=t.replace('/*ENGINE*/',eng).replace('/*K16*/',k16).replace('/*GZSCAN*/',gz).replace('/*PRESETS*/',json.dumps(pres))
# AF_MODE=shotgun builds the separate shotgun app (ampliconflow-shotgun.html) from the same source
mode=os.environ.get('AF_MODE','full')
t=t.replace('__APPMODE__',mode).replace('<title>ampliconflow demo</title>','<title>'+('AmpliconFlow Shotgun' if mode=='shotgun' else 'AmpliconFlow')+'</title>')
open(D+'/site/'+('ampliconflow-shotgun.html' if mode=='shotgun' else 'ampliconflow-demo.html'),'w').write(t)
print(len(t),'bytes')
