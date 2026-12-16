"""中文論文（公開版稿，待作者補齊聲明後可投稿／上傳預印本）：HHT 四基因錯義變異優先排序＋功能試驗對照＋非錯義初篩。
用法：python -I build_paper_zh_docx.py <HHT_work>  -> deliverables/HHT_中文論文_公開版.docx
數字盡量由 data/ 讀取；文字中的數字沿用英文預印本稿（2026-12-16 已與資料核對）。參考文獻沿用 _prep/v2dump.txt，另加 [26][27]（PubMed 已查證）。"""
import csv, json, re, sys
from pathlib import Path
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
W = Path(sys.argv[1]); D = W / "data"
E = json.load(open(D / "esm2/esm2_eval.json", encoding="utf-8"))
FB = json.load(open(D / "functional_benchmark/acvrl1_iwasa2023.json", encoding="utf-8"))
TRI = json.load(open(D / "nonmissense_triage.json", encoding="utf-8"))
cons = list(csv.DictReader(open(D / "consensus/Aim1_priority_batch_consensus.csv", encoding="utf-8-sig")))
old = {(r["gene"], r["variant_id"]) for r in csv.DictReader(open(D / "_pre_esm_2026-12-16/consensus/Aim1_priority_batch_consensus.csv", encoding="utf-8-sig"))}
kept = sum((r["gene"], r["variant_id"]) in old for r in cons)
refs = [re.sub(r"^\[\d+\] ", "", l) for l in open(W / "_prep/v2dump.txt", encoding="utf-8").read().splitlines() if re.match(r"^\[\d+\] ", l)]
assert len(refs) == 25
refs += ["Iwasa T, Urasaki A, Kakihana Y, et al. Computational and experimental analyses for pathogenicity prediction of ACVRL1 missense variants in hereditary hemorrhagic telangiectasia. J Clin Med. 2023;12(15):5002. doi:10.3390/jcm12155002",
         "Mallet C, Lamribet K, Giraud S, et al. Functional analysis of endoglin mutations from hereditary hemorrhagic telangiectasia type 1 patients reveals different mechanisms for endoglin loss of function. Hum Mol Genet. 2015;24(4):1142–1154. doi:10.1093/hmg/ddu531",
         "Guez J, Goodrich JK, Moldovan MA, et al. Integrating 730,947 exome sequences with clinical literature improves gene discovery. medRxiv [Preprint]. 2026. doi:10.64898/2026.03.23.26349081"]
S = FB["summary"]; ST = S["stats"]
tri_t = [r for r in TRI if r["category"] == "truncating"]; tri_s = [r for r in TRI if r["category"] == "splice"]
canon = [r for r in tri_s if r["canonical"]]
nmdp = sum(r["nmd"].startswith("NMD predicted") for r in tri_t); nmde = sum(r["nmd"].startswith("NMD escape") for r in tri_t)
nmdn = sum(r["nmd"] == "n/a" for r in tri_t); nmdu = len(tri_t) - nmdp - nmde - nmdn

doc = Document(); st = doc.styles["Normal"]; st.font.name = "Times New Roman"; st.font.size = Pt(11)
st.element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft JhengHei")
for n in ("Heading 1", "Heading 2", "Title"):
    s_ = doc.styles[n]; s_.font.name = "Times New Roman"; s_.element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft JhengHei")
for s in doc.sections: s.left_margin = s.right_margin = Cm(2.5); s.top_margin = s.bottom_margin = Cm(2.3)
def H(t, l=1): doc.add_heading(t, level=l)
def P(t, italic=False, bold=False, hl=False):
    p = doc.add_paragraph(); r = p.add_run(t); r.italic = italic; r.bold = bold
    if hl: r.font.color.rgb = RGBColor(0xC0, 0, 0)
    p.paragraph_format.space_after = Pt(6); p.paragraph_format.line_spacing = 1.25; return p
_P_raw = P
_cmap = {}
def _remap(t):
    def f(m):
        new = []
        for x in m.group(1).split(","):
            k = int(x)
            if k not in _cmap: _cmap[k] = len(_cmap) + 1
            new.append(_cmap[k])
        return "[" + ",".join(str(n) for n in sorted(new)) + "]"
    return re.sub(r"\[(\d+(?:,\d+)*)\]", f, t)
def P(t, italic=False, bold=False, hl=False): return _P_raw(_remap(t), italic, bold, hl)
def T(hdr, rows, fs=9):
    t = doc.add_table(rows=1, cols=len(hdr)); t.style = "Light Grid Accent 1"
    for i, h in enumerate(hdr): t.rows[0].cells[i].text = h
    for r in rows:
        c = t.add_row().cells
        for i, x in enumerate(r): c[i].text = str(x)
    for row in t.rows:
        _trPr = row._tr.get_or_add_trPr(); _cs = OxmlElement("w:cantSplit"); _trPr.append(_cs)
        for c in row.cells:
            for p in c.paragraphs:
                for run in p.runs: run.font.size = Pt(fs)
    doc.add_paragraph()
def FIG(path, w, cap):
    doc.add_picture(str(path), width=Cm(w)); doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    p = doc.add_paragraph(); r = p.add_run(cap); r.italic = True; r.font.size = Pt(9.5)
def ci(g, k): e = E[g][k]; return f"{e['auc']:.2f}（{e['ci'][0]:.2f}–{e['ci'][1]:.2f}）"
ES = "ESM-2 (零樣本)"
def _fld(par, instr):
    for typ in ("begin", None, "end"):
        r = par.add_run()
        if typ:
            fc = OxmlElement("w:fldChar"); fc.set(qn("w:fldCharType"), typ); r._r.append(fc)
        else:
            it = OxmlElement("w:instrText"); it.set(qn("xml:space"), "preserve"); it.text = instr; r._r.append(it)
sec = doc.sections[0]
hp = sec.header.paragraphs[0]; hp.text = "預印本稿，尚未經同儕審查｜非醫療建議"; hp.alignment = WD_ALIGN_PARAGRAPH.RIGHT
fp = sec.footer.paragraphs[0]; fp.alignment = WD_ALIGN_PARAGRAPH.CENTER; fp.add_run("第 "); _fld(fp, " PAGE "); fp.add_run(" 頁，共 "); _fld(fp, " NUMPAGES "); fp.add_run(" 頁")
for pp in (hp, fp):
    for r in pp.runs: r.font.size = Pt(8.5); r.font.color.rgb = RGBColor(0x59, 0x59, 0x59)


doc.add_heading("遺傳性出血性毛細血管擴張症（HHT）致病基因中意義未明錯義變異的計算預測與功能試驗優先排序：ENG、ACVRL1、SMAD4 與 GDF2", 0)
P("預印本稿，尚未經同儕審查。本文為研究整理，不構成醫療建議，不含劑量，也不宣稱任何治療療效。", bold=True)
P("作者：潘萊恩（Ryan Pan）　單位：獨立研究者（Independent researcher）")
P("通訊作者：潘萊恩　電子郵件：ryanpan.ra@gmail.com")
P("關鍵詞：遺傳性出血性毛細血管擴張症（HHT）；意義未明變異（VUS）；鼻出血；缺鐵性貧血；基因檢測；ENG；ACVRL1；SMAD4；GDF2；蛋白質結構；ESM-2", italic=True)

H("要點")
for t in ["HHT 的致病變異以截斷型為主，錯義變異只占 10–43%；錯義變異在基因檢測報告中常被列為意義未明（VUS），使診斷與家族篩檢停滯。",
          "我們只用公開資料建立透明的預測模型：致病錯義殘基偏向蛋白質內部、位置保守；留一基因交叉驗證的 AUC 為 0.85–0.98（良性標籤少的基因區間很寬）；零樣本語言模型 ESM-2 在 SMAD4 沒有鑑別力（AUC 0.53）。",
          "我們列出 64 筆建議優先做功能試驗的變異（補充表 1），並與已發表的 ACVRL1 功能試驗對照，方向一致，但只有 4 個陰性對照。",
          "另以規則式方法盤點截斷與剪接類 VUS，供專家人工複核的先後排序，不是分類。",
          "所有分數都不是臨床證據：不能取代功能試驗，也不得用於個別病人的診斷、篩檢或處置。"]:
    doc.add_paragraph(t, style="List Bullet")
H("名詞簡釋", 2)
T(["名詞", "簡釋"],
  [["VUS（意義未明變異）", "目前證據不足，無法判定為致病或良性的基因變異。"],
   ["ClinVar", "公開的變異判讀資料庫；其分類是他人判讀的結果，不是獨立的致病證據。"],
   ["ACMG/AMP", "美國醫學遺傳學會與分子病理學會的變異分類準則；本文分數不屬於可用證據。"],
   ["AUC", "區分兩類（如致病與良性）的能力，0.5 等於隨機猜測，1 為完美；只有 4–5 個樣本時區間很寬。"],
   ["留一基因驗證", "以其他三個基因訓練模型、在第四個基因上測試，避免同一基因的資訊洩漏。"],
   ["REVEL、ESM-2", "REVEL 為整合多種工具的錯義變異預測器；ESM-2 為蛋白質語言模型，不使用任何臨床標籤。"],
   ["NMD", "無義媒介性 mRNA 降解；提早終止的 mRNA 通常被降解，蛋白量減少而致病。"],
   ["LOEUF", "功能喪失觀察／預期比值的上界（gnomAD）；數值越低，代表該基因越不容許功能喪失。"],
   ["pLDDT", "AlphaFold 對每個殘基的信心分數（0–100）；本文以 70 以上視為可信。"],
   ["Hi-C、TAD、PC1", "Hi-C 為染色體構形捕捉實驗；TAD 為拓撲關聯域；PC1 為接觸矩陣的第一主成分，正值代表 A（活躍）區室。"],
   ["HUVEC", "人類臍靜脈內皮細胞，為 Hi-C 資料的來源。"],
   ["VCEP", "ClinGen 變異判讀專家小組（此處指引言所引的 HHT 專家小組）。"],
   ["PP3、BP4、BS1、PVS1", "ACMG/AMP 證據代碼：PP3 為計算證據支持有害；BP4 為計算證據支持無害；BS1 為等位基因頻率高於疾病預期（此處採降級的「Supporting」強度）；PVS1 為在以功能喪失為已知機轉的基因中的無效變異（如無義或移碼）。"]], fs=9)

H("摘要")
P("背景：遺傳性出血性毛細血管擴張症（HHT）主要由 ENG、ACVRL1 與 SMAD4 的單套不足造成；GDF2 是較少見且證據較弱的病因 [1,2]。錯義變異常被歸為意義未明變異（VUS），而功能試驗是稀缺資源。")
P("方法：我們以自行撰寫的轉錄本座標程式，把 2,527 筆 ClinVar 錯義變異對應到蛋白質殘基；從 AlphaFold 模型計算埋藏度與信心；以置換檢定檢驗致病殘基的位置富集；並建立可解釋的邏輯斯迴歸模型（結構、理化性質變化、直系同源保守性），以留一基因交叉驗證評估其預測 ClinVar 致病／可能致病與良性／可能良性標籤的能力。我們另與 REVEL 及零樣本蛋白質語言模型 ESM-2 比較，並整合成建議做功能試驗的 64 筆共識清單。我們再以已發表的 ACVRL1 功能試驗（25 個錯義變異）檢驗分數，並以規則式方法對 ClinVar 中分類為 VUS 或衝突的截斷與剪接變異做初篩。")
P(f"結果：錯義只占致病變異的少數（ENG 14%、ACVRL1 43%、SMAD4 10%、GDF2 29%）。致病殘基在 ENG 與 ACVRL1 顯著偏向埋藏（置換 p < 1e-4），在 ACVRL1 與 SMAD4 富集於已註解功能域。ACVRL1 胞外區致病殘基並未富集在 BMP10 介面（16% 對 33%），且多為半胱胺酸。留一基因 AUC 為 ENG 0.93、ACVRL1 0.93、SMAD4 0.93（不含保守性為 0.96）、GDF2 0.98；保守性改善 ENG 與 GDF2，對 SMAD4 沒有幫助。零樣本 ESM-2 的 AUC：ACVRL1 {ci('ACVRL1',ES)}、GDF2 {ci('GDF2',ES)}、ENG {ci('ENG',ES)}、SMAD4 {ci('SMAD4',ES)}（無訊號）。良性標籤稀少（ACVRL1 19、SMAD4 5），GDF2 僅 4 筆致病標籤，區間很寬。與已發表 ACVRL1 功能試驗對照（功能喪失 {S['n_loss']}、野生型樣 {S['n_wtlike']}），v4 與 ESM-2 的 AUC 皆為 {S['auc']['v4']:.2f}，但僅 4 個陰性，只能視為方向一致。")
P("結論：結構、保守性與語言模型分數可跨基因外推，能為功能試驗排序 VUS；但它們只是計算預測，不能取代功能證據，也不得作為個別病人的 ACMG/AMP 證據。我們公開完整流程與優先清單，供功能實驗室檢驗與推翻。")

H("English abstract", 2)
P("Title: Computational prediction and functional-assay prioritisation of missense variants of uncertain significance in the hereditary hemorrhagic telangiectasia (HHT) genes ENG, ACVRL1, SMAD4 and GDF2.", italic=True)
P("Background: HHT is caused mainly by haploinsufficiency of ENG, ACVRL1 and SMAD4; GDF2 is a rarer, less well-supported cause. Missense variants are often reported as variants of uncertain significance (VUS), and functional assays are scarce.")
P("Methods: We mapped 2,527 ClinVar missense variants to protein residues, derived AlphaFold-based structural features, built interpretable logistic-regression models that add orthologue conservation (leave-one-gene-out validation), compared them with REVEL and zero-shot ESM-2, and assembled a 64-variant consensus list for functional assays. We checked scores against a published ACVRL1 functional study (25 variants) and triaged truncating and splice VUS with transparent rules.")
P(f"Results: Missense variants are a minority of pathogenic variants (10-43%). Pathogenic residues were buried in ENG and ACVRL1 (permutation p < 1e-4). Leave-one-gene-out AUCs were 0.93 (ENG), 0.93 (ACVRL1), 0.93 (SMAD4; 0.96 without conservation) and 0.98 (GDF2); zero-shot ESM-2 AUCs were {E['ACVRL1'][ES]['auc']:.2f} (ACVRL1), {E['GDF2'][ES]['auc']:.2f} (GDF2), {E['ENG'][ES]['auc']:.2f} (ENG) and {E['SMAD4'][ES]['auc']:.2f} (SMAD4, no signal). Benign labels are scarce (ACVRL1 19, SMAD4 5; GDF2 has 4 pathogenic labels), so intervals are wide. Against the published ACVRL1 assay, the v4 model and ESM-2 each gave AUC {S['auc']['v4']:.2f}, but only 4 wild-type-like variants were available.")
P("Conclusions: Structure, conservation and language-model scores can rank VUS for functional testing, but they are computational predictions, not clinical evidence, and must not be used for individual patient diagnosis or management. Not peer reviewed; not medical advice.")

H("1. 前言")
P("HHT 是常染色體顯性血管疾病，致病變異集中在 BMP9/BMP10–ALK1（ACVRL1）–endoglin（ENG）–SMAD4 訊號軸 [1]。BMP9（由 GDF2 編碼）與 BMP10 是 ALK1 的高親和力配體，endoglin 是輔助受體，相關複合物已有晶體結構 [4,5]。ClinGen 的 HHT 變異審查專家小組已為 ENG 與 ACVRL1 訂定 ACMG/AMP 標準，並建議以 REVEL 作為 PP3/BP4 的電腦預測依據 [6,7]。")
P("對血液科醫師而言，反覆鼻出血、消化道出血與缺鐵性貧血是 HHT 常見的臨床問題。第二版國際指引涵蓋鼻出血、消化道出血、貧血與缺鐵、兒童照護等建議 [1]，具體建議（含基因檢測）請讀者查閱指引本文。然而基因檢測常回報 VUS，使分子結果在支持診斷與親屬檢測上受到限制。")
P("本研究不嘗試臨床分類，目標有四：（一）描述四個基因中致病錯義殘基在蛋白質結構上的位置；（二）建立可跨基因外推且透明的模型；（三）為 VUS 與分類衝突變異提出功能試驗優先清單，並用已發表的功能資料檢驗分數；（四）盤點占致病變異多數、卻未被錯義分析涵蓋的截斷與剪接變異中的 VUS。所有輸入皆為公開資料，未使用病人資料。")

H("2. 方法")
H("2.1 資料來源", 2)
P("ClinVar [8] 2026-10-11 版經由 gnomAD API 取得，並以 NCBI E-utilities 補入 2026-10-12 至 2026-12-09 的變動（23 筆重新分類、125 筆新增錯義紀錄）。基因與疾病的有效性及單套不足資料取自 ClinGen [2]（2026-12-07 查詢）。gnomAD v4 [28] 提供錯義頻率（grpmax 過濾等位基因頻率）、限制性與 REVEL [7] 分數。（gnomAD 計畫的架構與限制性指標見 [9]；本文使用的是 gnomAD v4 資料，資料取得日期見上。）結構使用 AlphaFold 模型 [10,11]（AF-P17813-F1、AF-P37023-F1、AF-Q13485-F1、AF-Q9UK05-F1）與 PDB 6SF3 [5]、5HZW [4]、1U7V [12]、5MEY [13]；功能域取自 InterPro/Pfam [14]；外顯子與一對一直系同源序列取自 Ensembl [15]（標準轉錄本 ENST00000373203、ENST00000388922、ENST00000342988、ENST00000581492；GRCh38）。HUVEC in situ Hi-C [17] 經 3D Genome Browser 2.0 API [16] 取得（資料集 120，GSE63525，hg38）。")
H("2.2 變異對應", 2)
P("我們未使用 VEP，而是直接由 Ensembl 外顯子把基因體座標換算成密碼子並轉譯（支援負股與多鹼基變化），並核對參考鹼基。一筆同時改變兩個相鄰殘基的紀錄（ACVRL1 12-51913180-GGGCC-AGCCT，p.[Gly48Glu;Ala49Pro]）保留為單一紀錄，不納入訓練，評分時取各殘基最大值，在富集檢定中兩個殘基都計入。標準編碼序列以外的 25 筆非致病／可能致病 ClinVar 錯義紀錄予以排除。SMAD4 第 496 與 500 密碼子造成 Myhre 症候群，機轉不同於 HHT 的單套不足 [18,19]；其 8 筆變異（4 筆 ClinVar 致病）不列入標籤、富集檢定與優先清單，但仍評分。")
H("2.3 結構特徵與位置富集", 2)
P("埋藏度定義為 AlphaFold 模型中 10 Å 內的 Cβ 原子數（甘胺酸用 Cα）。以 10,000 次置換比較致病殘基與隨機殘基的（a）位於 Pfam 功能域內的比例（所有殘基）與（b）平均埋藏度（pLDDT ≥ 70 的殘基），並以 Fisher 與 Mann-Whitney 檢定比較致病與良性殘基。ACVRL1–BMP10 介面取自 PDB 6SF3 [5] 的組裝 1（2:2 四聚體）；介面殘基定義為任一重原子距 BMP10 在 5 Å 內，檢定僅限已解析的 30–105 殘基。")
H("2.4 預測模型與評估", 2)
P("邏輯斯迴歸（特徵標準化、類別權重平衡）以 ClinVar 致病／可能致病（1）對良性／可能良性（0）訓練。基線特徵（M0）為：埋藏度、pLDDT、是否在功能域內、Grantham 距離 [20]（取已發表的表 2 數值）、疏水性變化絕對值 [21]、參考殘基為 Cys、參考殘基為 Gly、替代殘基為 Pro。M1 加入直系同源保守性：維持人類殘基的一對一直系同源比例，以及出現替換的比例。M2 另把 gnomAD 良性代理（grpmax FAF95 ≥ 1e-4，且非致病／可能致病或衝突）加入訓練。在共識清單與後續章節中，v3 指基線模型 M0，v4 指 M2（基線＋保守性＋良性代理）；SMAD4 以 v3 評分。針對 SMAD4，我們在看結果前預先指定四個額外特徵（旁系同源保守性、BLOSUM62 [22]、相對溶劑可及性 [23,24]、已知複合物介面）；M3 = M1 + 這些特徵，M4 = M0 + 這些特徵。評估一律採留一基因（以三個基因訓練、第四個基因測試），以 ClinVar 標籤為準；95% 信賴區間用 2,000 次 bootstrap；校準用巢狀 Platt scaling。REVEL 僅在 gnomAD 有收錄的變異子集上比較。")
H("2.5 零樣本蛋白質語言模型", 2)
P("使用 ESM-2（6.5 億參數，esm2_t33_650M_UR50D，MIT 授權）[3]。每個蛋白質的每個位置各遮罩一次並記錄 20 種胺基酸的對數機率；變異分數為 log p(替代) − log p(參考)，再轉成基因內百分位（該蛋白所有可能的單一殘基置換中，此分數比它更不傷害者的比例；越高越傷害）。過程未使用任何 ClinVar 標籤，因此不會有訓練洩漏。")
H("2.6 共識優先排序", 2)
P("名額：ENG、ACVRL1、SMAD4 各 A6／B6／C4；GDF2 為 A2／B2；另加 12 個對照（陽性與陰性）。A 級：v3 與 v4 分數皆 ≥ 0.8 的 VUS，REVEL 缺值或 ≥ 0.644，且（僅 ENG、ACVRL1、GDF2）ESM-2 百分位 ≥ 0.5。B 級：v3、v4、REVEL 與 ESM-2 之間最大差距 ≥ 0.4 的 VUS，依差距排序。C 級：ClinVar 分類衝突、平均模型分數最接近 0.5 的變異。SMAD4 僅用 v3（見結果）。每個殘基位置至多選一次。ESM-2 只用在留一基因 AUC 顯示有訊號的基因；門檻在最終執行前設定，未依標籤調整。")
H("2.7 染色質背景", 2)
P("從公開 API 取得 TAD、環（BEDPE）、區室 PC1（bigWig，50 kb）與 10 kb 接觸矩陣；計算各基因所在 TAD、與邊界距離、平均 PC1，以及 30 kb 內的環錨點。此部分僅為描述。")
H("2.8 以已發表功能試驗檢驗模型", 2)
P("我們以 Iwasa 等 2023 年論文 [26] 的 25 個 ACVRL1 錯義變異作為對照。該研究在 NIH-3T3 細胞以 BMP9 誘導 BRE-luciferase 報告基因與細胞表面染色評估功能：21 個失去或大幅降低訊號，4 個（D176Y、R200G、V205G、D235Y）在所有試驗中與野生型相似。標籤由論文文字與圖說人工讀出，並非原始數據。其中 7 個變異不在我們的資料內，以暫存副本、同一方法（相同模型與流程）評分，並驗證既有資料每列未變。ACVRL1 的 v3／v4 分數來自留一基因模型，沒有使用 ACVRL1 自己的標籤。以 exact Mann-Whitney 檢定與 2,000 次 bootstrap 評估 AUC。ENG 方面，Mallet 等 2015 [27] 的 31 個錯義突變（16 個似野生型、15 個致病）是理想對照，但因無法取得全文的逐一變異清單，本文未納入。")
H("2.9 截斷與剪接變異的規則式初篩", 2)
P("對象為 ClinVar 副本中分類為 VUS 或衝突的框移、無義、起始密碼子喪失、剪接及距外顯子 20 nt 內的內含子變異。截斷類：重建突變後的編碼序列，找出第一個提早終止密碼子（PTC），並以「PTC 位於最後一個外顯子連接點上游 50 nt 以上」的經驗法則預測無義媒介性 mRNA 降解（NMD）。剪接類：計算與最近外顯子邊界的距離、是否打到 ±1/2 位的 GT/AG 二核苷酸，以及略過最近外顯子後讀框是否維持。此為供人工複核的排序，未使用 SpliceAI 等剪接預測器，也沒有 RNA 資料。我們以 ClinVar 致病／可能致病的框移與無義變異檢查此規則（對照組）。")

H("3. 結果")
H("3.1 基因層級證據與變異類型", 2)
T(["基因", "ClinGen 有效性（HHT）", "單套不足", "LOEUF", "ClinVar 致病／可能致病", "其中錯義"],
  [["ENG", "Definitive", "Sufficient", "0.36", "613", "87（14%）"], ["ACVRL1", "Definitive", "Sufficient", "0.56", "572", "246（43%）"],
   ["SMAD4", "Definitive", "Sufficient", "0.21", "307", "31（10%）"], ["GDF2", "Moderate", "No evidence", "1.51", "14", "4（29%）"]])
P("截斷變異占多數；錯義只占致病變異的 10–43%。GDF2 的有效性為 Moderate，沒有單套不足證據，對功能喪失也不受限制（LOEUF ≈ 1.5），故其結果不應與其他三個基因同等看待。ClinVar 副本僅涵蓋外顯子 ±75 bp。")
FIG(W / "_prep/fig1_variant_types.png", 14, "圖 1. 四個基因 ClinVar 致病／可能致病變異的後果類型。")
H("3.2 致病錯義殘基偏向埋藏且集中於功能域", 2)
T(["基因", "致病殘基數", "位於功能域（致病 vs 全部）", "p", "埋藏度（致病 vs 全部）", "p"],
  [["ENG", "63", "21% vs 23%", "0.751", "21.2 vs 16.3", "<1e-4"], ["ACVRL1", "123", "84% vs 62%", "<1e-4", "20.6 vs 16.7", "<1e-4"], ["SMAD4", "19", "90% vs 56%", "0.0021", "19.3 vs 17.3", "0.045"]])
P("三個主要基因的致病殘基都較為埋藏（ENG 與 ACVRL1 很明顯；SMAD4 有 19 個殘基（已排除 Myhre 密碼子），屬邊緣）。ACVRL1（激酶與 GS 區）與 SMAD4（MH1/MH2）在 Pfam 功能域內富集；ENG 則否，可能因為我們取得的 Pfam 註解只標示 ENG 的 45–197 殘基。與良性殘基相比，ENG 與 ACVRL1 的埋藏度也有差異（p 分別為 3e-11 與 2.5e-05）。")
H("3.3 ACVRL1–BMP10 介面", 2)
P("在組裝 1 中，已解析的 76 個 ACVRL1 殘基有 25 個接觸 BMP10。已解析區段內 19 個致病殘基只有 3 個（W50、C69、G79；16%）位於介面，而全部殘基為 33%（富集 p = 0.986；耗竭 p = 0.054）。這 19 個中有 10 個是半胱胺酸，較符合二硫鍵與三指摺疊遭破壞，而非配體接觸喪失。檢定力有限（僅 2 個良性殘基）。")
H("3.4 錯義預測模型", 2)
T(["基因", "致病／良性標籤", "M0", "M1（+保守性）", "M2（+良性代理）"],
  [["ENG", "86/111", "0.846（0.79–0.90）", "0.929（0.89–0.96）", "0.926（0.89–0.96）"], ["ACVRL1", "241/19", "0.927（0.86–0.98）", "0.933（0.87–0.98）", "0.933（0.87–0.98）"],
   ["SMAD4", "27/5", "0.956（0.84–1.00）", "0.926（0.77–1.00）", "0.919（0.76–1.00）"], ["GDF2", "4/22", "0.886（0.68–1.00）", "0.977（0.90–1.00）", "0.977（0.91–1.00）"]])
FIG(W / "figures/HHT_model_v4_LOGO_AUC.png", 15, "圖 2. 留一基因 AUC 與 95% bootstrap 信賴區間。")
P("保守性是主要增益：ENG 由 0.846 升到 0.929（下界 0.79 升到 0.89），GDF2 由 0.89 升到 0.98；ACVRL1 無變化。gnomAD 良性代理影響很小（排除 ClinVar 良性後，在 VCEP 的 BS1_Supporting 門檻 grpmax FAF > 0.08% [6] 下已無可用代理；1e-4 時有 20 個）。在 gnomAD 有收錄的子集（ENG 116、ACVRL1 46 個變異）上，REVEL 對 M1 的 AUC：ENG 為 0.90 對 0.87，ACVRL1 為 0.90 對 0.90；REVEL 可能與 ClinVar 訓練資料重疊，且此子集偏向常見變異。")
P("SMAD4 是例外。其 VUS 位置的保守比例中位數為 0.98，使保守性特徵飽和並讓 v4 分數整體上移（p ≥ 0.8 的 VUS：v3 為 91 個、v4 為 292 個），但 AUC 並未改善（僅 5 個良性標籤）。因此 SMAD4 以基線模型排序。預先指定的四個 SMAD4 特徵沒有明確幫助：M3 為 0.941（成對差 +0.015，95% 區間 −0.03 到 +0.08）、M4 為 0.970（+0.015，區間 −0.04 到 +0.09）。介面特徵是最強的單一預測因子（17/27 致病對 0/5 良性位於介面），但 5 個良性殘基中有 4 個在沒有解析結構的連接區，該處的值代表「未涵蓋」而非「已知非介面」。校準後分數取決於訓練基因的標籤組成（ACVRL1 約 94% 的標籤為致病），僅宜用於排序。")
P("外部功能資料稀少：MaveDB 沒有這四個基因任何一個的多重試驗。在已發表的 SMAD4 報告基因試驗 [25] 中，測試的 8 個錯義變異全部功能喪失（W101C 為部分），而它們在本研究的分數都偏高（基線模型的 D351N 為 0.48），但該研究沒有測試良性變異，因此無法提供良性標籤。")
H("3.5 零樣本 ESM-2", 2)
rows = []
for g in ["ENG", "ACVRL1", "SMAD4", "GDF2"]:
    rows.append([g, f"{E[g]['n_P']}/{E[g]['n_B']}", ci(g, ES), ci(g, "v3"), ci(g, "v4")])
T(["基因", "致病／良性", "ESM-2 AUC（95% 區間）", "基線（v3）", "+保守性（v4）"], rows)
P("註：評估所用的標籤集與 3.4 節相同（已排除多鹼基紀錄）。ESM-2 在 ACVRL1 與 GDF2 區分良好，在 ENG 略遜於以保守性為基礎的模型。在 ENG 與 ACVRL1 的 VUS 中，它與其他分數的 Spearman 相關為 −0.11 到 0.36，表示它帶有部分獨立資訊。在 SMAD4 的 AUC 為 0.53（0.31–0.74），我們未在該基因使用。我們沒有檢驗原因；僅依序列的模型可能漏掉 MH2 同源三聚體介面，但這只是假說。信賴區間很寬（ACVRL1 19 個良性、GDF2 4 個致病、SMAD4 5 個良性）。")
H("3.6 功能試驗優先清單", 2)
P(f"共識清單共 64 筆（補充表 1）：A 級 20、B 級 20、C 級 12、對照 12（陽性 6、陰性 6）；可排序的 VUS 或衝突變異有 1,996 筆。加入 ESM-2 後保留 64 筆中的 {kept} 筆、替換 {64 - kept} 筆（ENG 5、ACVRL1 8、GDF2 1），各級名額不變。被替換的變異並非被判為良性，只是排在名額之後。B 級的分歧有基因特異的方向：ENG 多為基線分數高但以保守性為基礎的分數低（位置保守性差）；ACVRL1 與 SMAD4 多為 REVEL 高但模型分數低。功能試驗結果將顯示各基因哪一種證據較可靠。")
H("3.7 HUVEC 染色質背景", 2)
T(["基因", "TAD（hg38）", "TSS 至邊界", "區室（PC1）", "環"],
  [["ENG", "chr9:127,425,000–128,125,000", "270 kb", "A（+0.70）", "環包住基因"], ["ACVRL1", "chr12:51,350,000–52,100,000", "192 kb", "A（+1.00）", "環包住基因"],
   ["SMAD4", "chr18:50,775,000–51,100,000", "70 kb", "B（−0.03）", "5 個錨點 ≤ 30 kb"], ["GDF2", "chr10:44,900,000–48,675,000（人為產物）", "1,347 kb", "B（−0.18）", "無"]])
FIG(W / "figures/HHT_HUVEC_HiC_gene_context.png", 16, "圖 3. 各基因周圍（±500 kb）的 HUVEC Hi-C（GSE63525，hg38，10 kb）。虛線：TAD；綠圈：環；橘色：基因體；下方軌跡：PC1。")
P("ENG（700 kb 的 TAD）與 ACVRL1（750 kb 的 TAD）位於各自 TAD 內的 A 區室，並各被約 140 kb 與 80 kb 的環包住。SMAD4 的 3′ 端距一個匯集五個環錨點的邊界約 15 kb，PC1 接近 0。GDF2 位於 B 區室，與肝臟為主的表現相符，但訊號只涵蓋約 0.36 Mb，3.8 Mb 的 TAD 屬於呼叫產物的人為結果。這只是描述性背景，不代表調控關係；Hi-C 來自正常 HUVEC，不是病人或病灶細胞。")
H("3.8 與已發表 ACVRL1 功能試驗的對照", 2)
rk = S["rank_of_wtlike"]["v4"]
P(f"在 25 個變異中，v3、v4 與 ESM-2 區分「功能喪失（{S['n_loss']}）」與「野生型樣（{S['n_wtlike']}）」的 AUC 分別為 {ST['v3']['auc']:.2f}（95% 區間 {ST['v3']['ci95'][0]:.2f}–{ST['v3']['ci95'][1]:.2f}，單尾 p = {ST['v3']['p_one_sided']:.3f}）、{ST['v4']['auc']:.2f}（{ST['v4']['ci95'][0]:.2f}–{ST['v4']['ci95'][1]:.2f}，p = {ST['v4']['p_one_sided']:.3f}）與 {ST['esm_pct']['auc']:.2f}（{ST['esm_pct']['ci95'][0]:.2f}–{ST['esm_pct']['ci95'][1]:.2f}，p = {ST['esm_pct']['p_one_sided']:.3f}）。4 個野生型樣變異在 v4 的排名（25 個中，1 為最像致病）依序為 D176Y {rk['D176Y']}、R200G {rk['R200G']}、V205G {rk['V205G']}、D235Y {rk['D235Y']}。")
P("解讀必須謹慎：（一）只有 4 個野生型樣變異，區間很寬，這是方向一致而非準確度估計；（二）這 4 個變異皆曾在 HHT 病人身上被報告，體外功能正常不等於良性，另外原論文以 MaxEntScan 提出 D235Y 可能產生異常剪接位點，尚無實驗驗證；（三）21 個功能喪失變異多數同時是 ClinVar 致病／可能致病，故並非完全獨立的新證據；（四）僅為單一細胞系統、單一研究。")
H("3.9 截斷與剪接變異的初篩", 2)
P(f"在 ClinVar 副本中，分類為 VUS 或衝突的截斷變異有 {len(tri_t)} 筆、剪接相關變異有 {len(tri_s)} 筆（重複的 ClinVar 紀錄各計一列）。規則驗證：對 ClinVar 致病／可能致病的框移與無義變異，ENG 有 376/395 筆預測 NMD（可能逃過 1、無法對應 18），ACVRL1 為 221/261（30、10），SMAD4 為 191/239（41、7）；因此規則在 ENG 很乾淨，在 ACVRL1 與 SMAD4 約有 12–17% 落在「可能逃過 NMD」，單靠此規則無法判斷致病與否。")
P(f"截斷類 {len(tri_t)} 筆中，預測 NMD {nmdp} 筆（ENG 1、ACVRL1 1、SMAD4 4、GDF2 3），可能逃過 NMD {nmde} 筆，起始密碼子喪失 {nmdn} 筆，未能對應或位於編碼序列末端 {nmdu} 筆。剪接類 {len(tri_s)} 筆中，{len(canon)} 筆打到 ±1/2 位的 GT/AG 二核苷酸（SMAD4 15、ENG 3、ACVRL1 2），其餘落在剪接區或內含子；{len(canon)} 筆中有 12 筆被 ClinVar 標為剪接供體／受體變異，7 筆在 gnomAD 也有紀錄，需評估頻率。這類變異是否適用 PVS1 需視外顯子是否在讀框內、是否為最後外顯子等，應由遺傳專業人員判斷；此初篩僅用來決定人工複核的先後。")

H("4. 討論")
P("HHT 基因中的致病錯義殘基偏向位於埋藏、功能域內且保守的位置，符合錯義變異主要經由破壞摺疊而非移除特定接觸面發揮作用；這也解釋了為何 ACVRL1 胞外區的致病殘基多為半胱胺酸，且不集中於配體介面。這些特徵可跨基因外推（留一基因 AUC 0.85–0.98），因此良性標籤很少的基因仍可排序。")
P("儘管如此，這些指標並不支持把任何單一模型當作分類器：SMAD4 與 GDF2 的區間很寬，校準取決於標籤組成，且模型在中間分數的變異上彼此分歧（加入 ESM-2 後，共識清單 64 筆中有 14 筆被替換，見 3.6 節）。共識設計把「模型一致」（適合驗證性實驗）與「最大分歧」（適合最能消除不確定性的實驗）分開。與已發表 ACVRL1 功能資料的對照方向一致，但只有 4 個陰性，不足以量化準確度。截斷與剪接變異占致病變異的大宗，本文錯義分析並未涵蓋；其 VUS 的初篩顯示有一批值得由專家優先複核的對象。")
H("4.1 對臨床與血液科實務的意義（非醫療建議）", 2)
P("本研究不改變任何變異的臨床分類：檢測報告上的 VUS 仍是 VUS；診斷與處置應依臨床表現、家族史與專科評估（見國際指引 [1]）。分數高不等於致病，分數低也不等於良性。")
for t in ["對功能實驗室：提供一份透明、可被推翻的清單，協助決定先測哪些變異，縮短 VUS 重新分類所需的時間。",
          "對遺傳諮詢：說明某個 VUS 為何值得優先追蹤，以及哪些結果不宜過度解讀（例如 4 個在體外功能正常、卻曾在病人身上被報告的 ACVRL1 變異）。",
          "血液科醫師可以協助：詳實記錄 VUS 攜帶者的表型（鼻出血、消化道出血、貧血與缺鐵程度、血管畸形篩檢結果）與家族分離資料，並在病人同意下提供給檢驗單位或 HHT 專家中心；家族分離與表型特異性是 ACMG/AMP 重新分類時可用的證據，ENG 與 ACVRL1 的細則見 [6]。",
          "不應做的事：以本文分數決定診斷、篩檢、用藥，或據以通知家族成員做出處置。"]:
    doc.add_paragraph(t, style="List Bullet")
H("4.2 限制", 2)
for t in ["ClinVar 標籤有提交與審查偏誤；部分致病／可能致病錯義只有 0–1 顆星；同一基因中的致病變異可能代表不同機轉（已排除 SMAD4 Myhre 密碼子）。以 ClinVar 訓練與評估，並與 REVEL 等預測器比較，有循環論證的風險。",
          "良性標籤非常稀少（ACVRL1 19、SMAD4 5）；GDF2 僅 4 個致病標籤，且疾病證據較弱，這些基因的結果屬探索性。",
          "保守性只用一對一直系同源的相同比例，未做比對深度加權，在高度保守的 SMAD4 失去區辨力；其他 SMAD4 特徵在 5 個良性標籤下無法顯示改善。",
          "AlphaFold 單體模型無法呈現寡聚體介面與動態；介面特徵只涵蓋四段已解析的晶體區段，未解析區域被編為非介面。",
          "ESM-2 僅依序列，其在 SMAD4 失敗的原因未明。加入 ESM-2 後進入清單的變異尚未逐一評估實驗可行性。",
          "功能試驗對照只有 4 個野生型樣變異，標籤為人工從論文讀出；ENG 的 31 個突變對照因缺全文尚未使用。",
          "截斷與剪接初篩為規則式，無剪接預測器與 RNA 證據；轉錄本固定為四個基因各一條，部分 ClinVar 後果可能依另一轉錄本標註。",
          "標準轉錄本以外的 25 筆變異不在範圍；Hi-C 來自正常 HUVEC，且來源 API 未說明 TAD／環的呼叫方法。",
          "所有分數都未經功能驗證，不能作為 ACMG/AMP 證據（包括 PP3/BP4），也不得用於個別病人的診斷或處置。"]:
    doc.add_paragraph(t, style="List Bullet")
H("5. 結論")
P("結構、理化性質變化、直系同源保守性與零樣本語言模型合併後，可跨基因為 HHT 錯義變異排序。保守性對 ENG 與 GDF2 有幫助，對高度保守的 SMAD4 沒有；ESM-2 對 ACVRL1、GDF2 與 ENG 有幫助，對 SMAD4 沒有。與已發表 ACVRL1 功能試驗的對照方向一致，但樣本很小。我們提出 64 筆清單作為功能試驗的起點，並建議把結果回饋用於重新校準；在有功能證據之前，所有分數都只是排序輔助，不能用於個別病人的診斷或處置。若血液科與遺傳科能共同累積 VUS 攜帶者的表型與家族資料，將是讓這些變異重新分類的關鍵。")

H("資料與程式碼可得性")
P("程式碼與資料儲存庫：https://github.com/a0988148626-hash/hht-variant-analysis 。內容包含 scripts/（對應、模型、ESM-2 評分、共識、Hi-C、功能對照、截斷剪接初篩）、data/ 衍生表格與共識清單、圖、3D 檢視器，以及含執行說明的 README；程式碼採 MIT 授權。所有輸入皆為公開資料，取得日期見 2.1 節。因 REVEL 的再散布條款未查證，儲存庫與補充表均不含 REVEL 數值；其餘來源（ClinVar、gnomAD、PDB、AlphaFold DB、Ensembl、ESM-2）允許附註來源後散布衍生表格。")
P("存檔版本（v1.0.1）DOI：10.5281/zenodo.25297672（https://doi.org/10.5281/zenodo.25297672）；涵蓋所有版本的 DOI：10.5281/zenodo.25297123（https://doi.org/10.5281/zenodo.25297123）。")
H("聲明")
P("利益衝突：作者聲明無財務利益衝突。")
P("作者貢獻：作者設計本研究，並負責查核與全部內容；AI 工具協助分析與寫作（見下方 AI 工具使用聲明）。")
P("經費：本研究未獲特定經費。")
P("倫理：本研究僅使用公開、彙總且不可識別的資料，未涉及任何個人的基因或臨床資料，因此未送倫理審查。")
P("AI 工具使用：本研究使用 Anthropic 的大型語言模型 Claude，協助撰寫分析程式碼、產生圖表、起草與修訂稿件，以及協助文獻檢索與核對。研究設計、結果解讀與全部內容由作者負責；作者對內容的正確性、完整性與原創性負責，包括 AI 協助產生的部分。Claude 不是作者。")
P("聲明：本文為研究稿件，不提供醫療建議、治療或劑量建議，亦不宣稱任何治療療效。", italic=True)

H("參考文獻")
_missing = [k for k in range(1, len(refs) + 1) if k not in _cmap]
assert not _missing, ("uncited references", _missing)
for new, old in sorted((v, k) for k, v in _cmap.items()): _P_raw(f"[{new}] {refs[old-1]}")

doc.add_page_break(); H("補充表 1　功能試驗共識清單（64 筆）")
tl = {"A": "A 預測功能喪失", "B": "B 模型分歧", "C": "C ClinVar 衝突", "Co": "對照"}
rows = []
for r in cons:
    t = r["tier_c"]; tier = "對照（+）" if t.startswith("Control") and "positive" in t else "對照（−）" if t.startswith("Control") else tl[t[0]] if t[0] in "ABC" else t
    rows.append([r["gene"], r["protein_change"], tier, r["clin"].replace("Conflicting classifications of pathogenicity", "衝突").replace("Uncertain significance", "VUS"),
                 r["p_v3"], r["p_v4"] if r["gene"] != "SMAD4" else "—", (r.get("esm_pct") or "—") if r["gene"] != "SMAD4" else "—"])
P("未列出 REVEL 數值（再散布授權未查證）；A 級要求 REVEL 缺值或不反對，B 級的分歧分數也納入 REVEL。", italic=True)
T(["基因", "變異", "層級", "ClinVar", "v3", "v4", "ESM-2 百分位"], rows, fs=8)
doc.save(W / "deliverables/HHT_中文論文_公開版.docx"); print("saved")
