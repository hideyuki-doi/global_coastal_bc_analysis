# Prepare doc/report_*.html for pandoc -> Word: drop scripts/buttons, turn figure pairs into
# two-column tables, swap the JS-drawn chart for doc/report_assets/forest_design_dauc.png.
#   python3 scripts/report_html_for_docx.py doc/report_20261029.html /tmp/r.html
#   pandoc /tmp/r.html -f html -t docx --reference-doc=doc/reference_ja.docx \
#          --resource-path=doc --metadata title= -o doc/report_20261029.docx
import re, sys
s=open(sys.argv[1]).read()
s=re.sub(r'<style>.*?</style>','',s,flags=re.S)
s=re.sub(r'<script>.*?</script>','',s,flags=re.S)
s=re.sub(r'<link[^>]*>|<meta[^>]*>','',s)
s=re.sub(r'<title>.*?</title>','',s,flags=re.S)
s=re.sub(r'<nav .*?</nav>','',s,flags=re.S)
s=re.sub(r'<button[^>]*>.*?</button>','',s,flags=re.S)
s=re.sub(r'<span class="copy-status"[^>]*></span>','',s)
s=re.sub(r'<span class="chip (?:ok|warn)">(.*?)</span>',r'［\1］',s)
i=s.index('<div class="chart"'); j=s.index('<p class="caption">', i); k=s.index('</div>', j)+len('</div>')
cap=re.search(r'<p class="caption">(.*?)</p>', s[j:k], re.S).group(1).replace('各点にカーソルを合わせると値が出ます。','')
s=s[:i]+'<p><img src="report_assets/forest_design_dauc.png" width="16cm"></p>\n<p class="caption">'+cap+'</p>'+s[k:]
def pair(m):
    figs=re.findall(r'<figure>\s*<img src="([^"]+)"[^>]*>\s*<figcaption>(.*?)</figcaption>\s*</figure>', m.group(0), re.S)
    assert figs, m.group(0)[:200]
    w = "8cm" if len(figs)==2 else "5.3cm"
    return '<table><tr>'+''.join(f'<td><img src="{a}" width="{w}"><br>{c}</td>' for a,c in figs)+'</tr></table>'
s=re.sub(r'<div class="figpair">.*?</figure>\s*</div>', pair, s, flags=re.S)
s=re.sub(r'<div class="reply-bar">\s*<span class="eyebrow">(.*?)</span>\s*<span>\s*</span>\s*</div>', r'<h3>\1</h3>', s, flags=re.S)
s=s.replace('<div class="eyebrow">要点</div>','<h2>要点</h2>')
s=re.sub(r'<div class="eyebrow">Revision run report[^<]*</div>','',s)
s=re.sub(r'<h4>(.*?)</h4>', r'<p><strong>\1</strong></p>', s)
open(sys.argv[2],'w').write('<html><head><meta charset="utf-8"></head><body>'+s+'</body></html>')
print('tables', s.count('<table'), 'imgs', s.count('<img'), 'leftover figpair', 'figpair' in s)
