"""Assemble CTLab /new-report bundles from reviewed English manuscripts.
Run the skill's validator, inliner and publisher separately after assembly.
"""
import argparse
import base64
import hashlib
import html
import json
import re
import shutil
from pathlib import Path
import markdown
from latex2mathml.converter import convert

TEMPLATE=Path('/nfs/home/dsmutin/.cursor/skills/new-report/templates')
ROOT=Path(__file__).parent
EXTRA='''
body{background:#fff} .report-header{position:static;padding-left:calc(17rem + 2.75rem)}
.report-heading h1{font-weight:normal}.toc{max-height:92vh;overflow:auto;top:1rem}
.toc ul{list-style:none;padding-left:0}.toc li li{padding-left:.6rem;font-size:13px}
article{min-width:0} article p{margin:1rem 0}article h2{scroll-margin-top:1rem}
article img{max-width:100%;height:auto}.math-display,.table-scroll{overflow:auto;max-width:100%}
.math-display{margin:1.6rem 0;padding:.6rem 0}.math-inline{white-space:nowrap;display:inline-block;max-width:100%;overflow-x:auto;vertical-align:middle}math{font-family:math}
pre{overflow:auto;padding:1rem;background:#f5f8f6;border-left:3px solid #D785A6;font:13px/1.6 monospace}code{font-size:.85em}pre code{font-size:inherit}
a{color:#28664a}th{background:#eef6f0}td,th{vertical-align:top}section{margin-bottom:2rem}
@media(max-width:860px){.report-header{padding:1rem 1.25rem}.toc{max-height:none}.toc ul ul{display:none}}
@media print{.toc,.report-mark{display:none}.layout{display:block;padding:0}.report-header{padding:0}body{font-size:11pt}article h2{break-after:avoid}.math-display,figure{break-inside:avoid}pre{white-space:pre-wrap}}
'''


def assemble(name,out,slug):
    """Stage a reviewed manuscript with template, trace and local evidence."""
    source=ROOT/f'{name}.md';text=source.read_text();title=text.splitlines()[0].removeprefix('# ')
    out.mkdir(parents=True,exist_ok=False);downloads=out/'downloads';downloads.mkdir()
    shutil.copyfile(source,downloads/'full-methods.md')
    files=['downloads/full-methods.md'];refs=[];math=[]
    # Native MathML needs no external JS or namespace URL in an HTML document.
    def formula(m):
        value=convert(m.group(1) if m.group(1) is not None else m.group(2),display='block' if m.group(1) is not None else 'inline')
        value=re.sub(r' xmlns="[^"]+"','',value)
        math.append(f'<div class="math-display">{value}</div>' if m.group(1) is not None else f'<span class="math-inline">{value}</span>')
        return f'MATHPLACEHOLDER{len(math)-1}END'
    text=re.sub(r'\\\[(.*?)\\\]|\\\((.*?)\\\)',formula,text,flags=re.S)
    text=text.replace('/mnt/tank/scratch/dsmutin/cache/rna-velocity-validation/venv/bin/python','python').replace('/mnt/tank/scratch/dsmutin/cache/rna-velocity-validation/mpl','plot-cache').replace('/mnt/tank/scratch/dsmutin/cache/rna-velocity-validation','$RNA_CACHE').replace('/mnt/tank/opt/R/4.4.2/bin/Rscript','Rscript')
    md=markdown.Markdown(extensions=['tables','fenced_code','toc'],extension_configs={'toc':{'toc_depth':'2-3'}})
    body=md.convert(text)
    body=re.sub(r'<p>(MATHPLACEHOLDER\d+END)</p>',r'\1',body)
    body=re.sub(r'MATHPLACEHOLDER(\d+)END',lambda m:math[int(m.group(1))],body)
    body=re.sub(r'<h1.*?</h1>','',body,count=1,flags=re.S)
    def local_image(m):
        path=(ROOT/html.unescape(m.group(1))).resolve();assert path.is_file(),path
        mime='image/gif' if path.suffix=='.gif' else 'image/png'
        return 'src="data:'+mime+';base64,'+base64.b64encode(path.read_bytes()).decode()+'"'
    body=re.sub(r'src="([^"]+)"',local_image,body)
    def local_link(m):
        value=html.unescape(m.group(1))
        if value.startswith('#'):return m.group(0)
        if value.startswith(('https:','http:')):
            if value not in refs:refs.append(value)
            return f'href="references.html#source-{refs.index(value)+1}"'
        path=(ROOT/value).resolve();assert path.is_file(),path
        short=hashlib.sha256(value.encode()).hexdigest()[:6]+'-'+path.name
        shutil.copyfile(path,downloads/short);files.append('downloads/'+short)
        return f'href="downloads/{short}"'
    body=re.sub(r'href="([^"]+)"',local_link,body)
    body=body.replace('<table>','<div class="table-scroll"><table>').replace('</table>','</table></div>')
    method_id='2-the-processed-dataset-makes-an-mvp-possible-but-narrows-the-claim' if name=='rna-velocity' else '3-mathematics-behind-graph-construction'
    assert f'id="{method_id}"' in body
    body=body.replace(f'id="{method_id}"','id="methods"')
    toc=md.toc.replace(f'href="#{method_id}"','href="#methods"')
    # Wrap every top-level section for the template's intersection observer.
    pieces=re.split(r'(<h2 id="[^"]+">)',body);body=pieces[0]
    sections=[]
    for i in range(1,len(pieces),2):
        sid=re.search(r'id="([^"]+)"',pieces[i]).group(1)
        content=pieces[i]+pieces[i+1]
        heading=re.search(r'<h2[^>]*>(.*?)</h2>',content,re.S).group(1)
        body+=f'<section id="section-{sid}">{content}</section>'
        sections.append(dict(id=sid,title=re.sub('<[^>]+>','',heading),skill='new-report'))
    conclusion=('Retain finite-width geometry for fate probabilities and conditional pseudobulk regression for future expression. Segment and subgraph evidence must pass independent held-out checks; RNA velocity remains an unproven additional constraint in this prepared cohort.' if name=='rna-velocity' else 'Retain the tested compatibility fixes and equivalent sparse SNN kernel. Preserve default integration settings until an independently annotated multi-donor experiment demonstrates a meaningful biological-quality improvement.')
    body+=f'<section id="conclusion"><h2>Conclusions</h2><p>{conclusion}</p><p><a href="downloads/{name}.pdf">Download the report as PDF</a> · <a href="downloads/full-methods.md">Full methods and reproducible commands</a> · <a href="references.html">Literature references</a></p></section>'
    toc += '<a href="#conclusion">Conclusions</a>'
    sections.append(dict(id='conclusion',title='Conclusions',skill='new-report'))
    page=(TEMPLATE/'report.html').read_text().replace('lang="ru"','lang="en"').replace('Заголовок отчёта',html.escape(title)).replace('Краткое описание. Без путей, Job ID и служебных имён файлов.','Research report · 4 December 2026 · exploratory prepared-data experiments').replace('/~dsmutin/reports/projects/Genomed','/~dsmutin/reports/').replace('aria-label="Оглавление"','aria-label="Contents"')
    page=re.sub(r'(<nav class="toc"[^>]*>).*?(</nav>)',lambda m:m.group(1)+toc+m.group(2),page,flags=re.S)
    page=re.sub(r'(<article>).*?(</article>)',lambda m:m.group(1)+body+m.group(2),page,flags=re.S)
    (out/'index.html').write_text(page)
    (out/'report.css').write_text((TEMPLATE/'report.css').read_text()+EXTRA)
    shutil.copyfile(TEMPLATE/'report.js',out/'report.js')
    references='<!doctype html><html lang="en"><meta charset="utf-8"><title>Literature references</title><body><h1>Literature references</h1>'+''.join(f'<p id="source-{i}">[{i}] <a href="{html.escape(url)}">{html.escape(url)}</a></p>' for i,url in enumerate(refs,1))+'</body></html>'
    (out/'references.html').write_text(references)
    (downloads/'references.html').write_text(references);files+=['downloads/references.html',f'downloads/{name}.pdf']
    (out/'palette.json').write_text(json.dumps(dict(name='Botanical Rose',primary='#67B88B',secondary='#D785A6',accent='#D8B85A'),indent=2))
    manifest=dict(title=title,entrypoint='index.html',groups=[],language='en',created_by='dsmutin',downloads=sorted(set(files)))
    (out/'.ctlab-report.json').write_text(json.dumps(manifest,indent=2)+'\n')
    trace=dict(language='en',palette='palette.json',fonts=dict(prose='Georgia',sans='Liberation Sans',size=19,line_height=1.6),charts='Embedded scientific figures from committed numerical evidence; no external chart runtime',template='new-report/templates/report.html',logo='ctlab',group='other',slug=slug,sections=sections,authoring='Single-agent, per explicit user preference; outline approved 4 December 2026',references='External literature links collected in the local references download; MathML is native HTML')
    (out/'.ctlab-report-trace.json').write_text(json.dumps(trace,indent=2)+'\n')
    print(out)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('name',choices=['conos','rna-velocity']);p.add_argument('--out',type=Path,required=True);p.add_argument('--slug',required=True)
    args=p.parse_args();assemble(args.name,args.out,args.slug)
