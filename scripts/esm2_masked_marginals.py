"""ESM-2 (650M, MIT) 掩蔽邊際對數機率：對四個蛋白質每個位置遮罩一次，存 20 種胺基酸的 log-prob。
用法：python -I esm2_masked_marginals.py <HHT_work> [基因...]；輸出 data/esm2/<gene>_logprobs.npy 與 meta。每基因完成即存檔，可中斷續跑。"""
import sys, json, os, time, numpy as np, torch
from transformers import AutoTokenizer, AutoModelForMaskedLM
W = sys.argv[1]; genes = sys.argv[2:] or ["SMAD4", "GDF2", "ACVRL1", "ENG"]
REPO = "biohub/esm2_t33_650M_UR50D"   # facebook/esm2_t33_650M_UR50D 的官方轉址，授權 MIT
AA = "ACDEFGHIKLMNPQRSTVWY"
out = os.path.join(W, "data", "esm2"); os.makedirs(out, exist_ok=True)
tx = json.load(open(os.path.join(W, "data", "transcripts.json"), encoding="utf-8"))
tok = AutoTokenizer.from_pretrained(REPO); model = AutoModelForMaskedLM.from_pretrained(REPO, use_safetensors=True).eval()
aa_ids = [tok.convert_tokens_to_ids(a) for a in AA]
torch.set_num_threads(max(1, os.cpu_count() - 1))
for g in genes:
    f = os.path.join(out, f"{g}_logprobs.npy")
    if os.path.exists(f): print(g, "已存在，略過", flush=True); continue
    seq = tx[g]["prot"].rstrip("*"); L = len(seq); assert L <= 1022
    ids = tok(seq, return_tensors="pt")["input_ids"]; M = np.zeros((L, 20), np.float32); t0 = time.time()
    for i in range(L):
        x = ids.clone(); x[0, i + 1] = tok.mask_token_id
        with torch.no_grad(): lg = model(input_ids=x).logits[0, i + 1]
        M[i] = torch.log_softmax(lg, -1)[aa_ids].numpy()
        if i % 25 == 0: print(g, i, L, f"{time.time()-t0:.0f}s", flush=True)
    np.save(f, M); json.dump({"gene": g, "seq": seq, "model": REPO, "aa_order": AA}, open(os.path.join(out, f"{g}_meta.json"), "w"))
    print(g, "完成", f"{time.time()-t0:.0f}s", flush=True)
