"""Render the revised research-focused Chinese guide after findings are frozen.

The content and timing JSON are explicit inputs so the earlier presentation
cannot accidentally supply stale claims. This builder does not alter analyses.
"""
from pathlib import Path
import argparse
import html
import json


CSS = '''
body{max-width:920px;margin:40px auto;padding:0 26px;font-family:system-ui,-apple-system,"PingFang SC","Microsoft YaHei",sans-serif;font-size:17px;line-height:1.8;color:#222;background:#fff}
h1{font-size:29px;line-height:1.45;margin:0 0 12px}h2{font-size:23px;line-height:1.5;margin:38px 0 12px}h3{font-size:19px;margin:25px 0 7px}p{margin:10px 0}a{color:#174c76;text-decoration:underline}table{border-collapse:collapse;width:100%;margin:15px 0;font-size:15px}th,td{border:1px solid #ccc;padding:9px 12px;text-align:left;vertical-align:top}th{background:#f1f1f1}code,pre{font-family:ui-monospace,SFMono-Regular,Consolas,monospace;font-size:14px}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f5f5f5;padding:14px 16px;line-height:1.65}blockquote{margin:12px 0;padding-left:18px;border-left:2px solid #ccc;font-family:Georgia,"Times New Roman",serif;font-size:18px;line-height:1.65}.small{font-size:14px;color:#555}.english{font-family:Georgia,"Times New Roman",serif}li{margin:5px 0}dt{font-weight:650;margin-top:22px}dd{margin:8px 0 18px}nav{font-size:15px;margin:18px 0}nav a{margin-right:18px}@media print{body{max-width:none;margin:0;padding:0;font-size:11pt;line-height:1.55}h1{font-size:18pt}h2{font-size:15pt;margin-top:22px}h3{font-size:12pt}nav{display:none}h2,h3{break-after:avoid}blockquote,tr{break-inside:avoid}a{color:inherit}pre{font-size:9pt}blockquote{font-size:11pt}}
'''


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1])
    parser.add_argument('--content',type=Path,required=True,
                        help='Relative to root or absolute path to final guide content JSON')
    parser.add_argument('--timing',type=Path,required=True,
                        help='Relative to root or absolute path to revised timing JSON')
    parser.add_argument('--output',type=Path,default=Path('deliverables/PROJECT_GUIDE_ZH_Dec08.html'))
    parser.add_argument('--notes-output',type=Path,default=Path('deliverables/Presentation_Notes_6min_Dec08.txt'))
    args=parser.parse_args();root=args.root.resolve()
    def resolve(p):return p if p.is_absolute() else root/p
    content=json.loads(resolve(args.content).read_text())
    timing=json.loads(resolve(args.timing).read_text())
    slides=timing['slides'];assert len(slides)==timing['main_slides']
    seconds=sum(s['seconds'] for s in slides)
    assert seconds==timing['allocated_seconds']<=timing['talk_limit_seconds']
    assert seconds<=360 and timing['qa_seconds']==240
    e=html.escape
    parts=['<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">',
        '<meta name="viewport" content="width=device-width,initial-scale=1">',
        '<title>'+e(content['title'])+'</title><style>'+CSS+'</style></head><body>',
        '<h1>'+e(content['title'])+'</h1>',
        '<p class="small">'+e(content['subtitle'])+'</p>',
        '<p>'+e(content['opening'])+'</p>',
        '<nav>']
    for section in content['sections']:
        parts.append('<a href="#'+e(section['id'])+'">'+e(section['title'])+'</a>')
    parts+=['<a href="#talk">六分钟讲稿</a><a href="#qa">答辩问答</a></nav>']
    for section in content['sections']:
        parts+=['<h2 id="'+e(section['id'])+'">'+e(section['title'])+'</h2>']
        for block in section['blocks']:
            tag=block['type']
            if tag in ['p','h3','pre']:
                parts.append('<'+tag+'>'+e(block['text'])+'</'+tag+'>')
            elif tag in ['ul','ol']:
                parts.append('<'+tag+'>'+''.join('<li>'+e(t)+'</li>' for t in block['items'])+'</'+tag+'>')
            elif tag=='table':
                parts.append('<table><thead><tr>'+''.join('<th>'+e(t)+'</th>' for t in block['headers'])+'</tr></thead><tbody>')
                for row in block['rows']:
                    parts.append('<tr>'+''.join('<td>'+e(str(t))+'</td>' for t in row)+'</tr>')
                parts.append('</tbody></table>')
            elif tag=='files':
                parts.append('<ul>')
                for item in block['items']:
                    p=Path(item['href'])
                    assert not p.is_absolute() and not item['href'].startswith(('http:','https:'))
                    parts.append('<li><a href="'+e(item['href'])+'">'+e(item['label'])+'</a>：'+e(item['description'])+'</li>')
                parts.append('</ul>')
            else:
                raise ValueError('Unsupported guide block '+tag)
    parts += ['<h2 id="talk">六分钟 presentation 讲稿</h2>',
        '<p>主讲 '+str(timing['main_slides'])+' 页，计划 '+str(seconds//60)+' 分 '+str(seconds%60)+' 秒，演讲上限 6 分钟，随后 4 分钟 Q&amp;A。其余页面作为隐藏备份，只在对应问题出现时使用。</p>',
        '<table><thead><tr><th>Slide</th><th>计划秒数</th><th>累计</th></tr></thead><tbody>']
    running=0
    for slide in slides:
        running+=slide['seconds']
        parts.append(f'<tr><td>{slide["slide"]}</td><td>{slide["seconds"]}</td><td>{running//60}:{running%60:02d}</td></tr>')
    parts.append('</tbody></table>')
    for slide in slides:
        parts += [f'<h3>Slide {slide["slide"]}　{slide["seconds"]} 秒</h3>',
            '<blockquote lang="en">'+e(slide['english'])+'</blockquote>',
            '<p>'+e(slide['chinese'])+'</p>']
    parts += ['<h2 id="qa">四分钟 Q&amp;A 备答</h2>',
        '<p>先给一句直接回答，再补充一个理由。遇到方法细节时可以打开对应隐藏备份页。</p><dl>']
    for i, item in enumerate(content['qa'],1):
        parts += [f'<dt>{i}. '+e(item['question'])+'</dt>',
            '<dd><p>'+e(item['chinese'])+'</p><p lang="en" class="english">'+e(item['english'])+'</p></dd>']
    parts.append('</dl></body></html>')
    result='\n'.join(parts).replace('nav a{margin-right:18px}',
            'nav a{margin-right:18px;display:inline-block;white-space:nowrap}')
    assert '/Users/' not in result
    assert '<script' not in result and 'src="http' not in result
    out=resolve(args.output);out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(result,encoding='utf-8')
    notes=[content['title'],content['subtitle'],
           f"Main slides: {timing['main_slides']}; hidden backups: {timing['backup_slides']}",
           f"Planned speaking time: {seconds} seconds; talk limit: 360 seconds; Q&A: 240 seconds.",
           'The English text below is copied exactly from the frozen revised timing JSON.','']
    cumulative=0
    for slide in slides:
        cumulative+=slide['seconds']
        notes += [f"Slide {slide['slide']}  {slide.get('title','')}  ({slide['seconds']} seconds; cumulative {cumulative//60}:{cumulative%60:02d})",
                  slide['english'],'中文说明：'+slide['chinese'],'']
    note_path=resolve(args.notes_output);note_path.parent.mkdir(parents=True,exist_ok=True)
    note_path.write_text('\n'.join(notes),encoding='utf-8')
    print(out.relative_to(root),out.stat().st_size)
    print(note_path.relative_to(root),note_path.stat().st_size)


if __name__=='__main__':
    main()
