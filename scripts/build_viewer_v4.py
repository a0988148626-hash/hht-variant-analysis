"""Rebuild the standalone 3D viewer with the latest scores (2026-12-07; re-run 2026-12-09 after ClinVar refresh).
Scores: ENG/ACVRL1/GDF2 = v4 (M2) p_lof_like; SMAD4 = v3 (v4 conservation saturates). Hover shows v3, v4, REVEL.
Aim 1 tiers: consensus list (data/consensus/Aim1_priority_batch_consensus.csv). Myhre codons (SMAD4 496/500) shown as their own group.
Reuses the 3Dmol library and AlphaFold PDB text embedded in viewers/HHT_missense_VUS_3D_viewer.html (built by the original notebook).
Usage: python -I build_viewer_v4.py <HHT_work dir>
"""
import collections, csv, json, sys
from pathlib import Path

W = Path(sys.argv[1]); D_ = W / "data"
old = open(W / "viewers" / "HHT_missense_VUS_3D_viewer.html", encoding="utf-8").read()
i = old.find('<div class="vw" id="W">'); j = old.find("const DATA="); k = old.find(";const D=DATA.D", j)
seg = old[i:j]; a = seg.find("<script"); b = seg.rfind("<script")
HEAD, LIB = old[:i], seg[a:b]
assert "3Dmol" in LIB[:200] and LIB.rstrip().endswith("</script>")
STRUCT = json.loads(old[j + 11:k])["D"]
HEAD = HEAD.replace("<title>HHT 錯義變異 3D（含 VUS 預測分數）</title>", "<title>HHT 錯義變異 3D（2026-12-09 ClinVar 更新版：v4／SMAD4 v3，共識清單）</title>")

rows = json.load(open(D_ / "v4" / "missense_scored_groups.json"))
tier = {}
for r in csv.DictReader(open(D_ / "consensus" / "Aim1_priority_batch_consensus.csv", encoding="utf-8-sig")):
    t = r["tier_c"]; tier[(r["gene"], r["variant_id"])] = ("P" if "positive" in t else "N") if t.startswith("Control") else t[:1]
G = {"Pathogenic / likely pathogenic": "P", "Uncertain significance (VUS)": "U", "Conflicting": "C", "Benign / likely benign": "B", "Other": "O"}
V = {g: {} for g in STRUCT}; cnt = {g: collections.Counter() for g in STRUCT}
for x in rows:
    g = x["gene"]; c = "M" if x["group"].startswith("Myhre") else G[x["group"]]
    main = x["p_lof_like_v3"] if g == "SMAD4" else x["p_lof_like"]
    sec = f"v3 {x['p_lof_like_v3']:.2f}／v4 {x['p_lof_like']:.2f}" + (f"／REVEL {x['revel']:.2f}" if x.get("revel") is not None else "")
    V[g].setdefault(str(x["pos"]), []).append([x["protein_change"].replace("p.", ""), c, round(main, 3), tier.get((g, x["variant_id"]), ""), sec])
    cnt[g][c] += 1
# external Aim 1 candidates (not in ClinVar; outside the 64-variant quota list) -> shown as VUS-coloured, tier E, not counted in the ClinVar tallies
for r in csv.DictReader(open(D_ / "consensus" / "Aim1_external_candidates.csv", encoding="utf-8-sig")):
    pos = "".join(ch for ch in r["protein_change"] if ch.isdigit())
    V[r["gene"]].setdefault(pos, []).append([r["protein_change"].replace("p.", ""), "U", round(float(r["p_v4"]), 3), "E", f"v3 {float(r['p_v3']):.2f}／v4 {float(r['p_v4']):.2f}／不在 ClinVar（文獻：Zhao 2019 F20）"])
n_tier = collections.Counter(tier.values())
assert sum(n_tier.values()) == 64, n_tier
DATA = json.dumps({"D": STRUCT, "V": V, "cnt": cnt}, ensure_ascii=False)
n_all = sum(sum(c.values()) for c in cnt.values())

MARKUP = f'''<div class="vw" id="W">
<div class="bar"><b>HHT 錯義變異 3D：致病、衝突、良性與 VUS 預測分數（{n_all:,} 筆；ClinVar 更新後 2026-12-09；共識清單 2026-12-16 加入 ESM-2）</b><br>
<span id="gbtn"></span><button class="spin">自動旋轉：開</button><br>
<label><input type="checkbox" data-f="P" checked> <i class="dt" style="background:#d62728"></i>致病／可能致病</label>
<label><input type="checkbox" data-f="C" checked> <i class="dt" style="background:#ff7f0e"></i>分類衝突</label>
<label><input type="checkbox" data-f="U" checked> <i class="dt" style="background:linear-gradient(90deg,#c6dbef,#54278f)"></i>VUS（依預測分數）</label>
<label><input type="checkbox" data-f="B"> <i class="dt" style="background:#2ca02c"></i>良性／可能良性</label>
<label><input type="checkbox" data-f="M"> <i class="dt" style="background:#8c564b"></i>Myhre 密碼子（已排除）</label><br>
<label>VUS 最低預測分數 <input type="range" id="thr" min="0" max="1" step="0.05" value="0" style="vertical-align:middle;width:160px"> <b id="thrv">0.00</b></label>
<label><input type="checkbox" id="prio"> 只顯示 Aim 1 共識優先清單（A／B／C 組與對照）</label>
<div id="stat" class="cap"></div></div>
<div class="v" id="VV"></div>
<p class="cap">分數＝模型預測「像功能喪失型致病變異」的機率（0–1），為留一基因預測值。ENG、ACVRL1、GDF2 用 v4（結構＋直系同源保守性＋gnomAD 良性代理）；SMAD4 用 v3（保守性在 SMAD4 飽和）。滑鼠移到球上可看 v3、v4 與 REVEL。分數未校準，不是 ACMG 證據，也不是診斷。
Aim 1 分組為共識清單（ENG、ACVRL1、GDF2 另加 ESM-2 零樣本分數；外加＝使用者另列的 ACVRL1 L403V，不在 ClinVar，不占 64 筆名額；A＝v3、v4 皆 ≥0.8 且 REVEL 不反對；B＝模型間分歧最大；C＝ClinVar 分類衝突；＋／－＝陽性／陰性對照）。SMAD4 第 496、500 密碼子為 Myhre 症候群位置，不作標籤、不進清單，預設隱藏。
VUS 顏色由淺藍（低）到深紫（高）。拖曳旋轉、滾輪縮放。結構：AlphaFold DB；變異：ClinVar（gnomAD 副本，2026-10-11）；位置換算：Ensembl 轉錄本。僅供研究。</p></div>
'''
SCRIPT = '''<script>
(function(){const DATA=''' + DATA + ''';const D=DATA.D,V=DATA.V,cnt=DATA.cnt;
const NM={P:"致病",C:"衝突",U:"VUS",B:"良性",M:"Myhre（排除）",O:"其他"};
const v=$3Dmol.createViewer("VV",{backgroundColor:"white"});let gene="ENG",spin=true;const W=document.getElementById("W");
function ramp(p){const a=[198,219,239],b=[84,39,143];return "rgb("+a.map((x,i)=>Math.round(x+(b[i]-x)*p)).join(",")+")"}
function flags(){const f={};W.querySelectorAll("input[data-f]").forEach(c=>f[c.dataset.f]=c.checked);return f}
function draw(){const f=flags(),thr=+document.getElementById("thr").value,prio=document.getElementById("prio").checked;
 document.getElementById("thrv").textContent=thr.toFixed(2);
 v.removeAllLabels();v.clear();v.addModel(D[gene],"pdb");v.setStyle({},{cartoon:{color:"#d5dce8"}});
 const hov=[];
 for(const [pos,arr] of Object.entries(V[gene])){
  const vis=arr.filter(x=>f[x[1]]&&(x[1]!=="U"||x[2]>=thr)&&(!prio||x[3]!==""));
  if(!vis.length)continue;
  const cats=new Set(vis.map(x=>x[1]));let c=cats.has("P")?"P":cats.has("C")?"C":cats.has("U")?"U":cats.has("B")?"B":cats.has("M")?"M":"O";
  let col,r=1.0;if(c==="P"){col="#d62728";r=1.25}else if(c==="C")col="#ff7f0e";else if(c==="B")col="#2ca02c";else if(c==="M")col="#8c564b";else if(c==="U"){col=ramp(Math.max(...vis.filter(x=>x[1]==="U").map(x=>x[2])));r=1.1}else col="#999";
  v.addStyle({resi:+pos,atom:"CA"},{sphere:{radius:r,color:col}});hov.push(+pos)}
 v.setHoverable({resi:hov,atom:"CA"},true,(a,vw)=>{if(!a.label){const t="殘基 "+a.resi+"\\n"+V[gene][a.resi].map(x=>x[0]+"  "+NM[x[1]]+"  分數 "+x[2].toFixed(2)+"（"+x[4]+"）"+(x[3]?"  ["+({A:"A",B:"B",C:"C",P:"＋",N:"－",E:"外加"})[x[3]]+"]":"")).join("\\n");a.label=vw.addLabel(t,{position:a,backgroundColor:"black",fontColor:"white",fontSize:12})}},(a,vw)=>{if(a.label){vw.removeLabel(a.label);delete a.label}});
 v.zoomTo();v.render();v.spin(spin?"y":false,0.6);
 const c=cnt[gene];document.getElementById("stat").textContent=gene+"：ClinVar 錯義變異共 "+Object.values(c).reduce((a,b)=>a+b,0)+" 筆（致病 "+(c.P||0)+"、衝突 "+(c.C||0)+"、VUS "+(c.U||0)+"、良性 "+(c.B||0)+(c.M?"、Myhre 密碼子 "+c.M:"")+"）；分數來源 "+(gene==="SMAD4"?"v3":"v4")+"；目前畫面顯示 "+hov.length+" 個殘基。";}
const gb=document.getElementById("gbtn");Object.keys(D).forEach(g=>{const b=document.createElement("button");b.textContent=g;b.onclick=()=>{gene=g;gb.querySelectorAll("button").forEach(x=>x.classList.toggle("on",x===b));draw()};if(g===gene)b.className="on";gb.appendChild(b)});
W.querySelectorAll("input").forEach(i=>i.oninput=draw);
const sb=W.querySelector(".spin");sb.onclick=()=>{spin=!spin;sb.textContent="自動旋轉："+(spin?"開":"關");v.spin(spin?"y":false,0.6)};
draw();})();
</script>
</body></html>'''
out = W / "viewers" / "HHT_missense_3D_viewer_v4.html"
open(out, "w", encoding="utf-8").write(HEAD + MARKUP + LIB + SCRIPT)
print(out, "bytes", out.stat().st_size, "variants", n_all, "tiers", dict(n_tier), {g: dict(c) for g, c in cnt.items()})
