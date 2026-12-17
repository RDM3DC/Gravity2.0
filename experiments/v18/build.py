from pathlib import Path
import json
p=Path(__file__).resolve().parent
D=json.loads((p/'results.json').read_text())
(p/'tracking_explorer.html').write_text((p/'template.html').read_text().replace('__DATA__',json.dumps(D,separators=(',',':'))))
