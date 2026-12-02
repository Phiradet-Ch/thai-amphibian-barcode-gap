# -*- coding: utf-8 -*-
"""ขั้นที่ 18 — ทดสอบสมมติฐานที่ 3 และ 4

สมมติฐานที่ 3  ความครอบคลุมของข้อมูลแปรผันอย่างมีนัยสำคัญระหว่างวงศ์
               โดยวงศ์ที่มีจำนวนชนิดน้อยมีช่องว่างสูงกว่า
สมมติฐานที่ 4  ชนิดที่มีการกระจายกว้างข้ามพรมแดนมีแนวโน้มแสดงความแตกต่าง
               ทางพันธุกรรมภายในชนิดสูงกว่าชนิดถิ่นเดียวของประเทศไทย

ใช้การทดสอบแบบสุ่มสับเปลี่ยน (permutation test) ทั้งสองข้อ
เหตุผลคือไม่ต้องอาศัยข้อสมมติเรื่องการแจกแจง ซึ่งเหมาะกับข้อมูลที่มีจำนวน
ชนิดต่อวงศ์ไม่เท่ากันมาก และสัดส่วนบางกลุ่มมีขนาดตัวอย่างเล็ก
ทั้งยังคำนวณได้ด้วย NumPy โดยไม่ต้องพึ่งไลบรารีสถิติเพิ่ม

สมมติฐานที่ 4 นิยาม "การกระจายกว้างข้ามพรมแดน" ด้วยการที่ชนิดนั้นมิใช่
ชนิดถิ่นเดียวของประเทศไทย ซึ่งเป็นข้อมูลที่มีอยู่ในรายการอ้างอิงโดยตรง
"""
import os, sys, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import config as cfg

def find(fn, extra=()):
    for d in (cfg.DIR_OUT, os.path.join(cfg.BASE, "data")) + tuple(extra):
        p = os.path.join(d, fn)
        if os.path.exists(p):
            return p
    return None

def spearman_exact_p(rx, ry, max_perm=4_000_000):
    """ค่า p ของสหสัมพันธ์อันดับแบบนับครบทุกการเรียงสับเปลี่ยน

    เมื่อจำนวนกลุ่มน้อย การนับครบทำได้จริงและให้ค่า p ที่แม่นตรง
    ไม่มีความคลาดเคลื่อนจากการสุ่ม และทำซ้ำได้ตรงกันทุกครั้งโดยไม่ต้องระบุเมล็ดสุ่ม
    ซึ่งสำคัญมากเมื่อค่า p อยู่ใกล้เส้น 0.05 เพราะการสุ่มจะทำให้ข้ามเส้นไปมา

    ใช้สูตร rho = 1 - 6*sum(d^2)/(n*(n^2-1)) ซึ่งใช้ได้เมื่ออันดับไม่มีค่าผูกกัน
    การคำนวณผลรวมกำลังสองของผลต่างอันดับเร็วกว่าการเรียก corrcoef มาก
    จึงนับครบได้ถึงสิบกลุ่ม (10! = 3,628,800) ในเวลาไม่กี่นาที

    คืน (p สองทาง, จำนวนการเรียงสับเปลี่ยนทั้งหมด, แม่นตรงหรือไม่, p ทางเดียว)
    p ทางเดียว นับหางเดียวตามเครื่องหมายของ rho ที่สังเกตได้
    p สองทาง นับทั้งสองหาง ทั้งสองค่าใช้ค่าความคลาดเคลื่อนยอม tol ชุดเดียวกัน
    จึงรักษาอัตลักษณ์ p สองทาง = 2 x p ทางเดียว ไว้ได้พอดีทุกกรณี
    """
    import itertools, math
    n = len(rx)
    total = math.factorial(n)
    # ถ้ามีอันดับผูกกัน สูตร d^2 ใช้ไม่ได้ ต้องกลับไปใช้ corrcoef
    ties = len(set(rx)) < n or len(set(ry)) < n
    if total > max_perm or ties:
        return None, total, False, None
    denom = n * (n * n - 1)
    a = np.asarray(rx, dtype=float)
    b = np.asarray(ry, dtype=float)
    obs_signed = 1.0 - 6.0 * float(((a - b) ** 2).sum()) / denom
    obs = abs(obs_signed)
    tol = 1e-12
    k_two = 0
    k_one = 0
    for perm in itertools.permutations(b):
        d2 = 0.0
        for i in range(n):
            t = a[i] - perm[i]
            d2 += t * t
        r = 1.0 - 6.0 * d2 / denom
        if abs(r) >= obs - tol:
            k_two += 1
        if (r >= obs_signed - tol) if obs_signed >= 0.0 else (r <= obs_signed + tol):
            k_one += 1
    return k_two / total, total, True, k_one / total

def perm_se(p, n_perm):
    """ความคลาดเคลื่อนมาตรฐานของค่า p ที่ได้จากการสุ่มสับเปลี่ยน

    ค่า p จากการสุ่มเป็นค่าประมาณ มิใช่ค่าแม่นตรง การรันซ้ำด้วยเมล็ดต่างกัน
    จึงให้ค่าต่างกันเป็นปกติ **การไม่รายงานความคลาดเคลื่อนนี้ทำให้ผู้ที่รันซ้ำ
    เข้าใจว่าผลทำซ้ำไม่ได้ ทั้งที่เป็นพฤติกรรมที่ถูกต้องของวิธี**
    """
    return (p * (1 - p) / n_perm) ** 0.5

def perm_p(observed, null_stats, alternative="greater"):
    """ค่า p แบบสุ่มสับเปลี่ยน ใช้สูตร (จำนวนที่สุดขั้วกว่า + 1) / (รอบ + 1)
       การบวกหนึ่งป้องกันมิให้รายงานค่า p เท่ากับศูนย์ ซึ่งเป็นไปไม่ได้"""
    null_stats = np.asarray(null_stats)
    if alternative == "greater":
        k = int((null_stats >= observed).sum())
    else:
        k = int((null_stats <= observed).sum())
    return (k + 1) / (len(null_stats) + 1)

def test_h3(bri, n_perm, rng):
    print("=" * 66)
    print("สมมติฐานที่ 3  ความครอบคลุมแปรผันระหว่างวงศ์")
    print("=" * 66)
    d = bri.dropna(subset=["family"]).copy()
    # ความครอบคลุมรายชนิด = สัดส่วนมาร์กเกอร์หลักที่มีข้อมูล
    if "D1_alt" in d.columns:
        d["cov"] = d["D1_alt"]
        metric = "สัดส่วนมาร์กเกอร์หลักที่มีข้อมูล (D1_alt)"
    else:
        d["cov"] = (d.core_markers_present / 4).clip(0, 1)
        metric = "สัดส่วนมาร์กเกอร์หลักที่มีข้อมูล"
    print(f"  ตัวชี้วัดความครอบคลุม: {metric}")

    fam = (d.groupby("family")
             .agg(n_species=("accepted_name", "size"), mean_cov=("cov", "mean"))
             .reset_index().sort_values("mean_cov"))
    keep = fam[fam.n_species >= 3]
    print(f"  วงศ์ทั้งหมด {len(fam)} | ที่มีตั้งแต่ 3 ชนิดขึ้นไป {len(keep)}")

    sub = d[d.family.isin(keep.family)]
    grp = sub.groupby("family")["cov"]
    overall = float(sub["cov"].mean())
    obs = float(np.average((grp.mean() - overall)**2, weights=grp.size()))
    vals = sub["cov"].to_numpy()
    labs = sub.family.to_numpy()
    null = []
    for _ in range(n_perm):
        v = rng.permutation(vals)
        t = pd.DataFrame({"f": labs, "v": v}).groupby("f")["v"]
        null.append(float(np.average((t.mean() - float(v.mean()))**2,
                                     weights=t.size())))
    p = perm_p(obs, null)
    print(f"\n  ความแปรปรวนระหว่างวงศ์ที่สังเกตได้ {obs:.5f}")
    print(f"  ค่าเฉลี่ยภายใต้สมมติฐานว่าง        {np.mean(null):.5f}")
    _se = perm_se(p, n_perm)
    print(f"  **p = {p:.4f}** (สุ่มสับเปลี่ยน {n_perm:,} รอบ "
          f"ความคลาดเคลื่อนมาตรฐาน ±{_se:.4f})")
    print(f"    ช่วงที่คาดได้จากการรันซ้ำด้วยเมล็ดอื่น ประมาณ "
          f"{max(p-2*_se,0):.4f} ถึง {p+2*_se:.4f}")
    print(f"    **ค่านี้เป็นค่าประมาณ มิใช่ค่าแม่นตรง การรันซ้ำแล้วได้ค่าต่างกัน"
          f"ในช่วงนี้เป็นพฤติกรรมปกติของวิธี**")
    print(f"  -> {'ปฏิเสธสมมติฐานว่าง ความครอบคลุมแปรผันระหว่างวงศ์จริง' if p < 0.05 else 'ปฏิเสธสมมติฐานว่างไม่ได้'}")

    # ส่วนที่สองของสมมติฐาน วงศ์เล็กมีช่องว่างสูงกว่าหรือไม่
    x = np.log(keep.n_species.to_numpy(dtype=float))
    y = keep.mean_cov.to_numpy(dtype=float)
    rx, ry = pd.Series(x).rank().to_numpy(), pd.Series(y).rank().to_numpy()
    rho = float(np.corrcoef(rx, ry)[0, 1]) if rx.std() and ry.std() else np.nan
    print(f"\n  สหสัมพันธ์อันดับระหว่างจำนวนชนิดในวงศ์กับความครอบคลุมเฉลี่ย")
    if np.isnan(rho) or len(keep) < 4:
        # ค่าที่คำนวณไม่ได้ต้องรายงานว่าคำนวณไม่ได้ มิใช่ปล่อยให้กลายเป็นผลบวกลวง
        print(f"    คำนวณไม่ได้ — จำนวนวงศ์น้อยเกินไป หรือจำนวนชนิดต่อวงศ์เท่ากันหมด")
        print(f"    (วงศ์ที่ใช้ได้ {len(keep)} วงศ์ ต้องมีอย่างน้อย 4 และขนาดต้องต่างกัน)")
        p2 = np.nan
        keep.round(4).to_csv(os.path.join(cfg.DIR_OUT, "h3_family_coverage.csv"),
                             index=False, encoding="utf-8-sig")
        return dict(hypothesis="H3", p_variation=p, rho_size=np.nan,
                    p_size=np.nan, n_families=len(keep),
                    p_variation_se=None, p_variation_n_perm=None,
                    p_size_onesided=None, rho_size_all=None,
                    p_size_all=None, p_size_all_onesided=None,
                    n_families_all=None, tail_primary="onesided")
    p2, n_tot, exact, p2_one = spearman_exact_p(rx, ry)
    if not exact:
        null2 = [float(np.corrcoef(rx, rng.permutation(ry))[0, 1])
                 for _ in range(n_perm)]
        p2 = perm_p(abs(rho), np.abs(null2))
        p2_one = (perm_p(rho, null2) if rho >= 0
                  else perm_p(rho, null2, alternative="less"))
    how = f"นับครบ {n_tot:,} การเรียงสับเปลี่ยน" if exact else f"สุ่ม {n_perm:,} รอบ"
    print(f"    rho = {rho:+.3f} | p = {p2:.4f} (n = {len(keep)} วงศ์, {how})")
    if exact:
        print(f"    ค่า p นี้แม่นตรง ไม่ขึ้นกับเมล็ดสุ่ม")
    if p2 >= 0.05:
        print(f"    -> ไม่พบหลักฐานว่าวงศ์ที่มีชนิดน้อยมีช่องว่างสูงกว่า")
        print(f"       **ส่วนนี้ของสมมติฐานที่ 3 ไม่ได้รับการสนับสนุน**")
    elif rho < 0:
        print(f"    -> วงศ์ที่มีชนิดมากกลับมีความครอบคลุมต่ำกว่า ตรงข้ามกับที่ตั้งไว้")
    else:
        print(f"    -> วงศ์ที่มีชนิดน้อยมีความครอบคลุมต่ำกว่า ตรงตามที่ตั้งไว้")

    # ความไวของผลต่อการคัดวงศ์ออกทีละวงศ์
    # จำเป็นเพราะจำนวนวงศ์น้อย ผลจึงอาจขึ้นกับวงศ์ใดวงศ์หนึ่งเพียงวงศ์เดียว
    print(f"\n  ความไวต่อการคัดวงศ์ออกทีละวงศ์ (leave-one-out)")
    loo = []
    for fam_out in keep.family:
        k2 = keep[keep.family != fam_out]
        if len(k2) < 4:
            continue
        x2 = np.log(k2.n_species.to_numpy(dtype=float))
        y2 = k2.mean_cov.to_numpy(dtype=float)
        r2x, r2y = pd.Series(x2).rank().to_numpy(), pd.Series(y2).rank().to_numpy()
        if r2x.std() == 0 or r2y.std() == 0:
            continue
        r2 = float(np.corrcoef(r2x, r2y)[0, 1])
        p3, _, ex3, p3_one = spearman_exact_p(r2x, r2y)
        if not ex3:
            nl = [float(np.corrcoef(r2x, rng.permutation(r2y))[0, 1])
                  for _ in range(max(n_perm, 10000))]
            p3 = perm_p(abs(r2), np.abs(nl))
            p3_one = (perm_p(r2, nl) if r2 >= 0
                      else perm_p(r2, nl, alternative="less"))
        loo.append({"removed": fam_out, "rho": round(r2, 3),
                    "p_onesided": round(p3_one, 4),
                    "p": round(p3, 4), "exact": ex3})
    if loo:
        lt = pd.DataFrame(loo).sort_values("p")
        n_sig_one = int((lt.p_onesided < 0.05).sum())
        n_sig_two = int((lt.p < 0.05).sum())
        print(lt.to_string(index=False))
        print(f"    ยังมีนัยสำคัญ ค่าหลักทางเดียว {n_sig_one} จาก {len(lt)} กรณี")
        print(f"    ยังมีนัยสำคัญ อนุรักษ์นิยมสองทาง {n_sig_two} จาก {len(lt)} กรณี")
        if n_sig_one < len(lt) * 0.7:
            print(f"    **ผลอ่อนไหวต่อการคัดวงศ์ออก ต้องรายงานตารางนี้ควบคู่เสมอ**")
        lt.to_csv(os.path.join(cfg.DIR_OUT, "h3_leave_one_out.csv"),
                  index=False, encoding="utf-8-sig")

    # ผลเมื่อไม่คัดวงศ์เล็กออกเลย
    xa = np.log(fam.n_species.to_numpy(dtype=float))
    ya = fam.mean_cov.to_numpy(dtype=float)
    rax, ray = pd.Series(xa).rank().to_numpy(), pd.Series(ya).rank().to_numpy()
    ra = pa = pa_one = None
    if rax.std() and ray.std():
        ra = float(np.corrcoef(rax, ray)[0, 1])
        pa, na_tot, exa, pa_one = spearman_exact_p(rax, ray)
        if not exa:
            nla = [float(np.corrcoef(rax, rng.permutation(ray))[0, 1])
                   for _ in range(n_perm)]
            pa = perm_p(abs(ra), np.abs(nla))
            pa_one = (perm_p(ra, nla) if ra >= 0
                      else perm_p(ra, nla, alternative="less"))
        howa = "แม่นตรง" if exa else f"สุ่ม {n_perm:,} รอบ"
        print(f"\n  ถ้าไม่คัดวงศ์เล็กออกเลย ({len(fam)} วงศ์) "
              f"rho = {ra:+.3f} | p = {pa:.4f} ({howa})")

    print(f"\n  ห้าวงศ์ที่มีความครอบคลุมต่ำที่สุด (เฉพาะที่มีตั้งแต่ 3 ชนิด)")
    print(keep.head(5).round(3).to_string(index=False))
    keep.round(4).to_csv(os.path.join(cfg.DIR_OUT, "h3_family_coverage.csv"),
                         index=False, encoding="utf-8-sig")
    return dict(hypothesis="H3", p_variation=p,
                p_variation_se=round(perm_se(p, n_perm), 5),
                p_variation_n_perm=n_perm,
                rho_size=rho, p_size=p2, n_families=len(keep),
                p_size_onesided=p2_one,
                rho_size_all=ra, p_size_all=pa,
                p_size_all_onesided=pa_one, n_families_all=len(rax),
                tail_primary="onesided")

def test_h4(bri, struct, n_perm, rng):
    print("\n" + "=" * 66)
    print("สมมติฐานที่ 4  ชนิดที่กระจายกว้างมีความแตกต่างภายในชนิดสูงกว่าชนิดถิ่นเดียว")
    print("=" * 66)
    if struct is None:
        print("  !! ไม่พบไฟล์โครงสร้างภายในชนิด ข้ามการทดสอบนี้")
        return None
    d = bri[["accepted_name", "endemic_th", "family"]].merge(
        struct, left_on="accepted_name", right_on="species", how="inner")
    d["endemic_th"] = d["endemic_th"].astype(bool)
    # สัดส่วนของแต่ละกลุ่มที่เข้าการทดสอบได้ เป็นตัวบอกความลำเอียงของการคัดเลือก
    tot = bri.copy()
    tot["endemic_th"] = tot["endemic_th"].astype(bool)
    n_end_all, n_wide_all = int(tot.endemic_th.sum()), int((~tot.endemic_th).sum())
    n_end, n_wide = int(d.endemic_th.sum()), int((~d.endemic_th).sum())
    print(f"  ชนิดที่มีข้อมูลพอวิเคราะห์โครงสร้าง {len(d)} จาก {len(tot)}")
    print(f"    ถิ่นเดียวของไทย      {n_end:>4} จาก {n_end_all:>4} "
          f"({100*n_end/max(n_end_all,1):.1f}%)")
    print(f"    กระจายกว้างข้ามพรมแดน {n_wide:>4} จาก {n_wide_all:>4} "
          f"({100*n_wide/max(n_wide_all,1):.1f}%)")
    if n_end_all and n_wide_all:
        r_end, r_wide = n_end/n_end_all, n_wide/n_wide_all
        if r_wide > 0 and r_end / r_wide < 0.7:
            print(f"    **สัดส่วนที่เข้าการทดสอบได้ต่างกันมาก การเปรียบเทียบจึงลำเอียง**")
            print(f"    ชนิดถิ่นเดียวที่เหลือรอดเป็นกลุ่มที่มีลำดับมากผิดปกติ")
            print(f"    เมื่อเทียบกับชนิดถิ่นเดียวด้วยกัน มิใช่ตัวอย่างสุ่ม")
    if d.endemic_th.nunique() < 2:
        print("  !! มีเพียงกลุ่มเดียว ทดสอบไม่ได้")
        return None

    out = {}
    for col, lab, alt in [("structured", "สัดส่วนที่พบโครงสร้างภายในชนิด", "prop"),
                          ("sep_ratio", "อัตราส่วนการแยก", "mean")]:
        if col not in d.columns:
            continue
        v = d[col].astype(float).to_numpy()
        ok = ~np.isnan(v)
        v, e = v[ok], d.endemic_th.to_numpy()[ok]
        # ใช้มัธยฐานสำหรับอัตราส่วน เพราะค่าสุดขั้วจากชนิดที่มีลำดับน้อย
        # ดันค่าเฉลี่ยได้มากจนไม่สะท้อนกลุ่ม
        agg = (lambda z: float(np.median(z))) if col == "sep_ratio" \
              else (lambda z: float(np.mean(z)))
        obs = agg(v[~e]) - agg(v[e])
        null = []
        for _ in range(n_perm):
            ep = rng.permutation(e)
            null.append(agg(v[~ep]) - agg(v[ep]))
        p = perm_p(obs, null)
        p_two = min(1.0, 2 * min(perm_p(obs, null), perm_p(obs, null, "less")))
        print(f"\n  {lab}" + (" (มัธยฐาน)" if col == "sep_ratio" else ""))
        print(f"    กระจายกว้าง {agg(v[~e]):.3f} | ถิ่นเดียว {agg(v[e]):.3f}")
        print(f"    p สองทาง {p_two:.4f}")
        print(f"    ส่วนต่าง {obs:+.3f} | **p = {p:.4f}**")
        # ข้อความต้องไม่ขัดกับค่า p สองทางที่พิมพ์ไปก่อนหน้า
        if p < 0.05:
            print(f"    -> สนับสนุนสมมติฐาน")
        elif obs < 0 and p_two < 0.05:
            print(f"    -> **ไม่สนับสนุนสมมติฐาน และค่าที่สังเกตได้ชี้ไปทางตรงข้าม**")
            print(f"       (ชนิดถิ่นเดียวมีค่าสูงกว่า p สองทาง = {p_two:.4f})")
        else:
            print(f"    -> ไม่สนับสนุนสมมติฐาน และไม่พบความแตกต่างอย่างมีนัยสำคัญ")
        # ชื่อคอลัมน์ต้องบอกสถิติที่ใช้จริง มิฉะนั้นผู้อ่านลบกันเองแล้วไม่ตรงกับ diff
        stat = "median" if col == "sep_ratio" else "mean"
        out[col] = {"diff": obs, "p_onesided": p, "p_twosided": p_two,
                    "statistic": stat,
                    f"{stat}_widespread": agg(v[~e]),
                    f"{stat}_endemic": agg(v[e])}

    print(f"\n  **ข้อควรระวังในการตีความ** ชนิดถิ่นเดียวมักมีลำดับน้อยกว่า")
    print(f"  การตรวจพบโครงสร้างจึงยากกว่าโดยธรรมชาติ ความแตกต่างที่พบ")
    print(f"  อาจสะท้อนความเข้มของการศึกษามากกว่าชีววิทยา")
    if "n_seq" in d.columns:
        print(f"    จำนวนลำดับมัธยฐาน กระจายกว้าง "
              f"{d[~d.endemic_th].n_seq.median():.0f} | "
              f"ถิ่นเดียว {d[d.endemic_th].n_seq.median():.0f}")
    d.round(4).to_csv(os.path.join(cfg.DIR_OUT, "h4_structure_by_endemism.csv"),
                      index=False, encoding="utf-8-sig")
    return dict(hypothesis="H4", tail_primary="onesided", **{f"{k}_{kk}": vv
                                    for k, d2 in out.items()
                                    for kk, vv in d2.items()})

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bri", default="species_bri_extended.csv")
    ap.add_argument("--structure", default=None,
                    help="ไฟล์ cluster_structure_*.csv จากขั้นที่ 16")
    ap.add_argument("--perm", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=20690824)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)

    pb = find(a.bri)
    if not pb:
        raise SystemExit(f"!! ไม่พบ {a.bri}")
    bri = pd.read_csv(pb)
    print(f"อ่าน {os.path.basename(pb)} : {len(bri)} ชนิด")

    struct = None
    if a.structure:
        ps = find(os.path.basename(a.structure), extra=(os.path.dirname(a.structure),))
        if ps:
            struct = pd.read_csv(ps)
            print(f"อ่าน {os.path.basename(ps)} : {len(struct)} ชนิด")
        else:
            print(f"!! ไม่พบ {a.structure}")

    rows = [r for r in (test_h3(bri, a.perm, rng),
                        test_h4(bri, struct, a.perm, rng)) if r]
    pd.DataFrame(rows).to_csv(os.path.join(cfg.DIR_OUT, "hypothesis_tests.csv"),
                              index=False, encoding="utf-8-sig")
    print(f"\nบันทึกสรุปที่ out/hypothesis_tests.csv")
    print(f"เมล็ดสุ่ม {a.seed} — ระบุไว้ในบทที่ 3 เพื่อให้ทำซ้ำได้ตรงกัน")

if __name__ == "__main__":
    main()
