"""CoMIR-style learned representations (Pielawski et al., NeurIPS 2020) for BSD <-> AFM registration.
Two small CNNs map each modality to a 1-channel image; trained with an InfoNCE-like loss so that the
normalised cross-correlation of the two maps peaks at the true (zero) offset against other offsets.
Training data: randomised phantoms from phantom_py (seeds disjoint from the workbench dev/test seeds).
Run: python3 train_comir.py 300 900   (300 phantom pairs, 900 steps; about 20 min on a laptop CPU)."""
import json, sys, time
import numpy as np
import torch, torch.nn as nn, torch.nn.functional as F
import os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from phantom_py import make, N

torch.manual_seed(0)
OUT = HERE + '/'


def prep(x):  # x - box(x, 16), then standardise  (same as JS: blur r=16 box, count-normalised)
    lo = F.avg_pool2d(x, 33, stride=1, padding=16, count_include_pad=False)
    y = x - lo
    m = y.mean(dim=(2, 3), keepdim=True); s = y.std(dim=(2, 3), keepdim=True) + 1e-6
    return (y - m) / s


class Enc(nn.Module):
    def __init__(s, c=16):
        super().__init__()
        s.l = nn.ModuleList([nn.Conv2d(1, c, 3, padding=1), nn.Conv2d(c, c, 3, padding=2, dilation=2),
                             nn.Conv2d(c, c, 3, padding=4, dilation=4), nn.Conv2d(c, 1, 1)])
    def forward(s, x):
        x = prep(x)
        for i, l in enumerate(s.l):
            x = l(x)  # zero padding (the JS encoder in comir.mjs does the same)
            if i < 3: x = F.relu(x)
        return x


def ncc_shifts(a, b, shifts, m=48):
    # a, b: (B,1,N,N). For each shift s=(sx,sy): ncc of a vs b moved by s, on the interior
    out = []
    A = a[:, :, m:-m, m:-m]
    A = (A - A.mean(dim=(2, 3), keepdim=True)) / (A.std(dim=(2, 3), keepdim=True) + 1e-6)
    for sx, sy in shifts:
        Bs = torch.roll(b, shifts=(sy, sx), dims=(2, 3))[:, :, m:-m, m:-m]
        Bs = (Bs - Bs.mean(dim=(2, 3), keepdim=True)) / (Bs.std(dim=(2, 3), keepdim=True) + 1e-6)
        out.append((A * Bs).mean(dim=(1, 2, 3)))
    return torch.stack(out, 1)  # (B, S)


def main():
    rs = np.random.default_rng(12345)
    t0 = time.time(); pool = []
    NP = int(sys.argv[1]) if len(sys.argv) > 1 else 240
    for i in range(NP):
        bsd, afm, _ = make(rs)
        pool.append((bsd, afm))
    print('generated', NP, 'pairs in', round(time.time() - t0), 's', flush=True)
    fb, fa = Enc(), Enc()
    opt = torch.optim.Adam(list(fb.parameters()) + list(fa.parameters()), lr=2e-3)
    steps = int(sys.argv[2]) if len(sys.argv) > 2 else 1500
    near = [(x, y) for x in range(-3, 4) for y in range(-3, 4) if (x, y) != (0, 0)]
    for it in range(steps):
        idx = rs.integers(0, len(pool), 4)
        k = int(rs.integers(0, 4)); fl = rs.random() < 0.5
        def aug(a):
            a = np.rot90(a, k)
            return np.ascontiguousarray(a[:, ::-1] if fl else a)
        B = torch.tensor(np.stack([aug(pool[j][0]) for j in idx]))[:, None]
        A = torch.tensor(np.stack([aug(pool[j][1]) for j in idx]))[:, None]
        far = [tuple(int(v) for v in rs.integers(-40, 41, 2)) for _ in range(40)]
        far = [s for s in far if max(abs(s[0]), abs(s[1])) > 3]
        shifts = [(0, 0)] + near + far
        za, zb = fb(B), fa(A)
        logits = ncc_shifts(za, zb, shifts) * 30.0
        loss = F.cross_entropy(logits, torch.zeros(len(idx), dtype=torch.long))
        opt.zero_grad(); loss.backward(); opt.step()
        if it % 100 == 0:
            print(it, round(loss.item(), 4), 'p0', round(torch.softmax(logits, 1)[:, 0].mean().item(), 3), round(time.time() - t0), 's', flush=True)
    W = {name: {k: v.detach().numpy().tolist() for k, v in m.state_dict().items()} for name, m in [('bsd', fb), ('afm', fa)]}
    json.dump(W, open(OUT + 'comir_weights.json', 'w'))
    print('saved', flush=True)


if __name__ == '__main__':
    main()
