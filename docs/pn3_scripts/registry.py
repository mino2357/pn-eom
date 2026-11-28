"""Store of accepted results (docs/fokker_3pn.md section 15).

A result enters the store only through register(), which refuses it unless every acceptance check passed.  Each entry records the data,
the checks with their values, the command that produced it and the SHA-256 of the source files it depends on.  Other scripts read results
only through load(); `python3 registry.py` lists the entries and marks those whose source files have changed since acceptance (stale).
No result is copied by hand into a script or a document."""
import json, hashlib, os, sys, datetime
HERE=os.path.dirname(os.path.abspath(__file__)); STORE=os.path.join(HERE,'accepted')
class Rejected(Exception): pass
def _sha(path): return hashlib.sha256(open(os.path.join(HERE,path),'rb').read()).hexdigest()
def _dsha(data): return hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()
def register(name,data,checks,sources,command,note=''):
    """checks: list of (name, passed, value);  sources: file names relative to this directory"""
    failed=[c[0] for c in checks if not c[1]]
    if failed or not checks: raise Rejected('%s not registered; failed checks: %s'%(name,failed or 'no checks given'))
    entry={'name':name,'data':data,'data_sha256':_dsha(data),'checks':[{'name':c[0],'passed':True,'value':str(c[2]) if len(c)>2 else ''} for c in checks],
           'sources':{s:_sha(s) for s in sources},'command':command,'note':note}
    os.makedirs(STORE,exist_ok=True); json.dump(entry,open(os.path.join(STORE,name+'.json'),'w'),indent=1,sort_keys=True)
    return entry
def entry(name):
    e=json.load(open(os.path.join(STORE,name+'.json')))
    assert _dsha(e['data'])==e['data_sha256'], 'the stored data of %s were modified after acceptance'%name
    return e
def load(name): return entry(name)['data']
def stale(e): return [s for s,h in e['sources'].items() if not os.path.exists(os.path.join(HERE,s)) or _sha(s)!=h]
if __name__=='__main__':
    print('| entry | checks passed | stale sources | note |\n|---|---|---|---|')
    for fn in sorted(os.listdir(STORE)):
        e=entry(fn[:-5]); st=stale(e)
        print(f"| `{e['name']}` | {len(e['checks'])}: "+'; '.join(c['name']+(' ('+c['value']+')' if c['value'] else '') for c in e['checks'])+f" | {', '.join(st) if st else 'none'} | {e['note']} |")
