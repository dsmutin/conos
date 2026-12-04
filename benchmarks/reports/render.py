"""Render the two English manuscripts as offline HTML with native MathML.
Dependencies: Markdown 3.x and latex2mathml 3.81.0. No external web assets.
"""
import argparse
import base64
import html
import mimetypes
import re
from pathlib import Path
import markdown
from latex2mathml.converter import convert

CSS='''
:root {color-scheme:light; --ink:#23352b; --green:#67b88b; --rose:#d785a6;}
*{box-sizing:border-box} body{margin:0;background:#fff;color:var(--ink);font:19px/1.65 Georgia,serif}
a{color:#28664a;text-underline-offset:3px} a:hover{color:#8f365a}
header, main{margin-left:19rem;max-width:1120px;padding:2rem 3rem}
header{padding-bottom:0;border-bottom:3px solid var(--green)} header p{font:14px/1.5 Arial,sans-serif;color:#58665d}
h1{font-size:2.25rem;line-height:1.2;font-weight:normal;margin:.5rem 0 1.5rem}
h2{font-size:1.7rem;line-height:1.3;margin:3rem 0 1rem;font-weight:normal;border-top:1px solid #dfe9e2;padding-top:1.2rem}
h3{font-size:1.28rem;line-height:1.4;margin-top:2rem} p{margin:1rem 0}
nav{position:fixed;left:0;top:0;width:18rem;height:100vh;overflow:auto;background:#f6faf7;padding:2rem 1.2rem;font:14px/1.5 Arial,sans-serif;border-right:1px solid #e1e9e3}
nav ul{list-style:none;padding-left:0} nav li{margin:.8rem 0} nav li li{padding-left:.6rem;font-size:12px} nav a{text-decoration:none} nav strong{letter-spacing:.08em;font-size:12px}
figure{margin:2rem 0} img{max-width:100%;height:auto} figcaption{font:14px/1.5 Arial,sans-serif;color:#526357;margin-top:.7rem}
.table-scroll{overflow:auto;margin:1.7rem 0} table{width:100%;border-collapse:collapse;font:14px/1.5 Arial,sans-serif} th,td{padding:10px 12px;border-bottom:1px solid #dce7df;text-align:left;vertical-align:top} th{background:#edf5ef} tr:nth-child(even){background:#fafcfb}
pre{overflow:auto;padding:1.2rem;background:#f4f7f5;border-left:3px solid var(--rose);font:13px/1.6 monospace} code{font-size:.85em} pre code{font-size:inherit}
.math-display{overflow:auto;padding:1rem .25rem;margin:1.5rem 0;font-size:1.04em} math{font-family:math;line-height:normal} .math-inline{white-space:nowrap}
footer{margin-top:3rem;padding:1rem 0;border-top:1px solid #dce7df;font:13px/1.5 Arial,sans-serif}
@media(max-width:1000px){nav{position:static;width:auto;height:auto;border-right:0;border-bottom:1px solid #dce7df} nav ul{columns:2} nav li li{display:none}header,main{margin:0;padding:1.5rem}h1{font-size:1.9rem}}
@media(max-width:550px){body{font-size:17px}nav ul{columns:1}nav{padding:1rem}header,main{padding:1rem}h2{font-size:1.45rem}th,td{padding:8px}table{font-size:12px}}
@media print{nav{display:none}header,main{margin:0;max-width:none;padding:.2in}body{font-size:11pt}h1{font-size:24pt}h2{font-size:18pt;break-after:avoid}.math-display,figure,table{break-inside:avoid}a{color:inherit}pre{white-space:pre-wrap} .table-scroll{overflow:visible}}
'''


def render(source,destination):
    text=source.read_text();title=text.splitlines()[0].removeprefix('# ')
    math=[]
    def replace(m):
        latex=m.group(1) if m.group(1) is not None else m.group(2)
        display=m.group(1) is not None
        value=convert(latex,display='block' if display else 'inline')
        math.append(f'<div class="math-display">{value}</div>' if display else f'<span class="math-inline">{value}</span>')
        return f'MATHPLACEHOLDER{len(math)-1}END'
    text=re.sub(r'\\\[(.*?)\\\]|\\\((.*?)\\\)',replace,text,flags=re.S)
    md=markdown.Markdown(extensions=['tables','fenced_code','toc'],extension_configs={'toc':{'toc_depth':'2-3'}})
    body=md.convert(text)
    body=re.sub(r'<p>(MATHPLACEHOLDER\d+END)</p>',r'\1',body)
    body=re.sub(r'MATHPLACEHOLDER(\d+)END',lambda m:math[int(m.group(1))],body)
    body=body.replace('<table>','<div class="table-scroll"><table>').replace('</table>','</table></div>')
    def image(m):
        path=(source.parent/html.unescape(m.group(1))).resolve();assert path.is_file(),path
        mime=mimetypes.guess_type(path)[0]
        return 'src="data:'+mime+';base64,'+base64.b64encode(path.read_bytes()).decode()+'"'
    body=re.sub(r'src="([^"]+)"',image,body)
    def link(m):
        value=html.unescape(m.group(1))
        if value.startswith(('https:','http:','#','mailto:')):return m.group(0)
        path=(source.parent/value).resolve();assert path.is_file(),path
        return 'href="'+path.as_uri()+'"'
    body=re.sub(r'href="([^"]+)"',link,body)
    heading=re.search(r'<h1.*?</h1>',body,re.S).group(0);body=body.replace(heading,'',1)
    output=f'''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>{html.escape(title)}</title><style>{CSS}</style></head><body><nav aria-label="Contents"><strong>SCIENTIFIC REPORT · 2026</strong>{md.toc}</nav><header>{heading}<p>English research report · 4 December 2026 · offline edition</p></header><main>{body}<footer>Exploratory results. Sources, assumptions and unperformed experiments are identified in the text. Mathematical expressions use native MathML; figures are embedded for offline viewing.</footer></main></body></html>'''
    destination.write_text(output)
    print(destination, len(output.encode()),'bytes;',len(math),'math expressions')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True,help='Output directory for untracked HTML files')
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    for name in ['rna-velocity','conos']:render(Path(__file__).parent/f'{name}.md',args.out/f'{name}.html')
