"""Add a Chinese/English toggle to the (REVEL-free) public 3D viewer.
Usage: python -I make_bilingual_viewer.py <in.html> <out.html>
The input is the single-language (Traditional Chinese) public viewer. The script rewrites only the UI text
(body labels, caption, tooltip/status strings); the embedded DATA, the 3Dmol.js library and the drawing logic are untouched.
Default language: English unless the browser language starts with 'zh' or the URL has ?lang=zh (or ?lang=en)."""
import re, sys

src, out = sys.argv[1], sys.argv[2]
s = open(src, encoding="utf-8").read()


def rep(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a[:60])
    s = s.replace(a, b)


def B(zh, en):
    return f'<span class="zh">{zh}</span><span class="en">{en}</span>'


# ---- head: language bootstrap + CSS --------------------------------------------------------------------------
rep('<html lang="zh-Hant">', '<html lang="en" data-l="en">')
rep("</style></head>",
    'html[data-l=en] .zh,html[data-l=zh] .en{display:none}.bar .lang{float:right;margin:0 0 0 8px}</style>'
    '<script>(function(){var q=new URLSearchParams(location.search).get("lang"),n=(navigator.language||"").toLowerCase();'
    'var l=(q==="zh"||q==="en")?q:(n.indexOf("zh")===0?"zh":"en");document.documentElement.dataset.l=l;'
    'document.documentElement.lang=l==="zh"?"zh-Hant":"en"})()</script></head>')

# ---- body labels ---------------------------------------------------------------------------------------------
TITLE_ZH = "HHT 錯義變異 3D：致病、衝突、良性與 VUS 預測分數（2,527 筆；ClinVar 更新後 2026-12-09；共識清單 2026-12-16 加入 ESM-2）"
TITLE_EN = ("HHT missense variants in 3D: pathogenic, conflicting, benign and VUS prediction scores (2,527 variants; "
            "ClinVar refreshed 2026-12-09; ESM-2 added to the consensus list 2026-12-16)")
rep(f"<b>{TITLE_ZH}</b>", f'<button class="lang" type="button"></button><b>{B(TITLE_ZH, TITLE_EN)}</b>')
for zh, en in [
    ("致病／可能致病", "Pathogenic / likely pathogenic"),
    ("分類衝突", "Conflicting classifications"),
    ("VUS（依預測分數）", "VUS (by predicted score)"),
    ("良性／可能良性", "Benign / likely benign"),
    ("Myhre 密碼子（已排除）", "Myhre codons (excluded)"),
    ("只顯示 Aim 1 共識優先清單（A／B／C 組與對照）", "Show only the Aim 1 consensus priority list (groups A/B/C and controls)"),
]:
    if zh.startswith("只顯示"):
        rep("> " + zh + "</label>", "> " + B(zh, en) + "</label>")
    else:
        rep("</i>" + zh + "</label>", "</i>" + B(zh, en) + "</label>")
rep("<label>VUS 最低預測分數 <input", "<label>" + B("VUS 最低預測分數", "Minimum VUS predicted score") + " <input")
rep('<button class="spin">自動旋轉：開</button>', '<button class="spin">Auto-rotate: on</button>')

m = re.search(r'<p class="cap">(.*?)</p></div>', s, re.S)
assert m, "caption not found"
zh_cap = m.group(1)
assert "本公開版不含 REVEL" in zh_cap
EN_CAP = (
    "Score = the model-predicted probability that a variant resembles a loss-of-function pathogenic variant (0–1), as a "
    "leave-one-gene-out prediction. ENG, ACVRL1 and GDF2 use v4 (structure + ortholog conservation + gnomAD benign proxies); "
    "SMAD4 uses v3 (conservation saturates in SMAD4). Hover over a sphere to see the v3 and v4 scores. This public version does "
    "not include REVEL values (redistribution terms not verified). Scores are uncalibrated, are not ACMG evidence and are not a diagnosis.\n"
    "Aim 1 groups form the consensus list (ENG, ACVRL1 and GDF2 also carry zero-shot ESM-2 scores; \"ext.\" = the ACVRL1 L403V variant "
    "added separately by the author, not in ClinVar and not counted in the 64; A = v3 and v4 both ≥0.8 (the original rule also required "
    "REVEL not to disagree; REVEL values are not shown in this public version); B = largest disagreement among models; "
    "C = conflicting ClinVar classifications; + / − = positive / negative controls). SMAD4 codons 496 and 500 are Myhre syndrome "
    "positions, are not used as labels or in the list, and are hidden by default.\n"
    "VUS colors run from light blue (low) to dark purple (high). Drag to rotate, scroll to zoom. Structures: AlphaFold DB; variants: "
    "ClinVar (gnomAD copy, 2026-10-11); position mapping: Ensembl transcripts. For research use only; not medical advice."
)
s = s.replace(m.group(0), f'<p class="cap zh">{zh_cap}</p><p class="cap en">{EN_CAP}</p></div>')

# ---- script: i18n helpers and patched strings -----------------------------------------------------------------
rep('const NM={P:"致病",C:"衝突",U:"VUS",B:"良性",M:"Myhre（排除）",O:"其他"};',
    'const L0=()=>document.documentElement.dataset.l==="zh";const T=(z,e)=>L0()?z:e;\n'
    'const NMD={P:["致病","pathogenic"],C:["衝突","conflicting"],U:["VUS","VUS"],B:["良性","benign"],M:["Myhre（排除）","Myhre (excluded)"],O:["其他","other"]};\n'
    'const NM=new Proxy({},{get:(_,k)=>NMD[k][L0()?0:1]});\n'
    'const TL=s=>L0()?s:s.replace(/／/g," / ").replace("不在 ClinVar（文獻：Zhao 2019 F20）","not in ClinVar (literature: Zhao 2019 F20)");')
rep(r'''"殘基 "+a.resi+"\n"+V[gene][a.resi].map(x=>x[0]+"  "+NM[x[1]]+"  分數 "+x[2].toFixed(2)+"（"+x[4]+"）"+(x[3]?"  ["+({A:"A",B:"B",C:"C",P:"＋",N:"－",E:"外加"})[x[3]]+"]":""))''',
    r'''T("殘基 ","Residue ")+a.resi+"\n"+V[gene][a.resi].map(x=>x[0]+"  "+NM[x[1]]+"  "+T("分數 ","score ")+x[2].toFixed(2)+T("（"," (")+TL(x[4])+T("）",")")+(x[3]?"  ["+({A:"A",B:"B",C:"C",P:T("＋","+"),N:T("－","−"),E:T("外加","ext.")})[x[3]]+"]":""))''')
rep('''document.getElementById("stat").textContent=gene+"：ClinVar 錯義變異共 "+Object.values(c).reduce((a,b)=>a+b,0)+" 筆（致病 "+(c.P||0)+"、衝突 "+(c.C||0)+"、VUS "+(c.U||0)+"、良性 "+(c.B||0)+(c.M?"、Myhre 密碼子 "+c.M:"")+"）；分數來源 "+(gene==="SMAD4"?"v3":"v4")+"；目前畫面顯示 "+hov.length+" 個殘基。";}''',
    '''const tot=Object.values(c).reduce((a,b)=>a+b,0),sr=gene==="SMAD4"?"v3":"v4";
 document.getElementById("stat").textContent=L0()?(gene+"：ClinVar 錯義變異共 "+tot+" 筆（致病 "+(c.P||0)+"、衝突 "+(c.C||0)+"、VUS "+(c.U||0)+"、良性 "+(c.B||0)+(c.M?"、Myhre 密碼子 "+c.M:"")+"）；分數來源 "+sr+"；目前畫面顯示 "+hov.length+" 個殘基。"):(gene+": "+tot+" ClinVar missense variants (pathogenic "+(c.P||0)+", conflicting "+(c.C||0)+", VUS "+(c.U||0)+", benign "+(c.B||0)+(c.M?", Myhre codons "+c.M:"")+"); score source "+sr+"; "+hov.length+" residues shown.");}''')
rep('''const sb=W.querySelector(".spin");sb.onclick=()=>{spin=!spin;sb.textContent="自動旋轉："+(spin?"開":"關");v.spin(spin?"y":false,0.6)};
draw();})();''',
    '''const sb=W.querySelector(".spin");
function spinTxt(){sb.textContent=T("自動旋轉：","Auto-rotate: ")+(spin?T("開","on"):T("關","off"))}
sb.onclick=()=>{spin=!spin;spinTxt();v.spin(spin?"y":false,0.6)};
const lb=W.querySelector(".lang");
function applyLang(){const z=L0();document.documentElement.lang=z?"zh-Hant":"en";
 document.title=z?"HHT 錯義變異 3D（2026-12-09 ClinVar 更新版：v4／SMAD4 v3，共識清單）":"HHT missense variants in 3D (ClinVar refresh 2026-12-09: v4 / SMAD4 v3, consensus list)";
 lb.textContent=z?"English":"中文";spinTxt();draw()}
lb.onclick=()=>{document.documentElement.dataset.l=L0()?"en":"zh";applyLang()};
applyLang();})();''')

open(out, "w", encoding="utf-8", newline="").write(s)
print("written", out, len(s))
