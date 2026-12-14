"""Rebuild the article index and capture candidate captions in an external cache.
Python 3.10+, standard library. Usage: python fetch.py ../figure-cache
"""
from pathlib import Path
import sys, json, re, time, csv
from urllib.request import Request, urlopen
from urllib.parse import urlencode
from concurrent.futures import ThreadPoolExecutor
from xml.etree import ElementTree as ET

BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
MATCH = re.compile(r"\berror[\s‐‑–-]+bars?\b", re.I)
JOURNALS = {
 "PGen": ("1553-7404", "10.1371/journal.pgen.", "PLOS Genetics"),
 "Genetics": ("1943-2631", "10.1093/genetics/", "GENETICS"),
 "MBoC": ("1939-4586", "10.1091/mbc.", "Molecular Biology of the Cell")
}

def query(issn):
    return f'ISSN:{issn} AND PUB_YEAR:[2023 TO 2025] AND TITLE_ABS:"Saccharomyces cerevisiae" AND OPEN_ACCESS:Y'

def read(url, f):
    if f.exists(): return f.read_bytes()
    for attempt in range(3):
        try:
            with urlopen(Request(url,headers={'User-Agent':'FigureCaptionData/1.0 (Open research, figure metadata)'}),timeout=30) as resp:
                data=resp.read()
            if f.suffix=='.xml': ET.fromstring(data)
            else: json.loads(data)
            f.write_bytes(data)
            return data
        except Exception:
            if attempt==2: raise
            time.sleep(2+attempt)

def text(e):
    return " ".join("".join(e.itertext()).split()) if e is not None else ""

def run(root):
    root.mkdir(exist_ok=True,parents=True)
    (root/"xml").mkdir(exist_ok=True)
    candidates={}
    excluded=[]
    for journal, (issn, short, name) in JOURNALS.items():
        q=query(issn)
        url=BASE+'search?'+urlencode({'query':q,'format':'json','pageSize':500})
        o=json.loads(read(url,root/f"{journal}.json"))
        entries=o['resultList']['result']
        if len(entries)!=o['hitCount']:raise RuntimeError("Increase page size")
        print(journal,len(entries),flush=True)
        for d in entries:
            if not d.get("pmcid") or not d['doi'].lower().startswith(short):
                raise RuntimeError('Check identifiers')
            if 'research-article' not in d.get('pubType','').split('; '):
                excluded.append([name,d['pubYear'],d['pmcid'],d['doi'],d['pubType']])
                continue
            rec=(journal,int(d['pubYear']),d['doi'])
            if candidates.setdefault(d['pmcid'],rec)!=rec:raise ValueError('Conflicting PMCID')
    print("Unique research articles",len(candidates),"excluded",excluded,flush=True)
    def one(pmc):
        journal,year,doi=candidates[pmc]
        name=JOURNALS[journal][-1]
        file=root/"xml"/(pmc+"-aws.xml")
        url="https://pmc-oa-opendata.s3.amazonaws.com/"+pmc+".1/"+pmc+".1.xml"
        doc=ET.fromstring(read(url,file))
        assert doc.tag=="article" and doi.lower() in [text(d).lower() for d in doc.findall("./front/article-meta/article-id")], (pmc, doc.tag)
        assert doc.get('article-type')=='research-article', (pmc,doc.get('article-type'))
        hits=[]
        for fig in doc.findall('./body//fig'):
            caption=text(fig.find('caption'))
            if MATCH.search(caption): hits.append([text(fig.find("label")),fig.get("id",""),caption])
        return [name,year,pmc,doi,len(doc.findall('./body//fig')),len(hits)],hits
    entries=[]
    captions={}
    failed=[]
    with ThreadPoolExecutor(5) as pool:
        futures={k:pool.submit(one,k) for k in sorted(candidates,key=lambda k:candidates[k])}
        for k,f in futures.items():
            try:
                info,hits=f.result()
                entries.append(info)
                if hits:captions[k]=hits
                if len(entries)%10==0: print("Checked",len(entries),flush=True)
            except Exception as e:
                print('Fetch problem',k,type(e).__name__,str(e)[:110],flush=True)
                failed.append(k)
    if failed: raise SystemExit("Retry "+str(failed))
    for f,fields,rows in [('screening.csv',['journal','year','pmcid','doi','figures','eligible'],entries),
                          ('excluded.csv',['journal','year','pmcid','doi','reason'],excluded)]:
        with (root/f).open('w',encoding='utf-8-sig',newline='') as stream:
            w=csv.writer(stream)
            w.writerow(fields)
            w.writerows(rows)
    (root/'captions.json').write_text(json.dumps(captions,ensure_ascii=False,indent=2),encoding='utf8')
    for j in JOURNALS.values():
        part=[r for r in entries if r[0]==j[-1]]
        print(j[-1],len(part),'figures',sum(r[-2] for r in part),'contributing papers',sum(r[-1]>0 for r in part),'eligible',sum(r[-1] for r in part))

if __name__=="__main__":run(Path(sys.argv[1]))
