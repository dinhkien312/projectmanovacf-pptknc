# manova_cafe.py
# De tai 12: MANOVA 1 nhan to - chat luong ca phe theo vung xuat xu
# Code chay theo dung thu tu cac muc trong bai tieu luan (Chuong 3 va Chuong 4)
# Du lieu dau vao: data_coffee_origin.xlsx (sheet dau tien)

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.patches import Ellipse

pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)

bien = ["Caffeine", "Moisture", "pH", "TDS", "Fragrance", "Aftertaste"]
vung = ["Đắk Lắk", "Lâm Đồng", "Sơn La", "Quảng Trị"]
mau = {"Đắk Lắk": "#c0392b", "Lâm Đồng": "#2471a3",
       "Sơn La": "#1e8449", "Quảng Trị": "#d68910"}
p = len(bien)          # so bien
g = len(vung)          # so nhom
alpha = 0.05

# =========================================================
# 3.1 TIEN XU LY DU LIEU
# =========================================================
df = pd.read_excel("data_coffee_origin.xlsx")
print("So quan trac tho n =", len(df))

# --- Bang 3.1: so o du lieu thieu ---
print("\n--- Bang 3.1. So o du lieu thieu theo tung bien ---")
print(df[bien].isna().sum().to_frame("So o thieu").T)

df = df.dropna().reset_index(drop=True)          # loai bo theo danh sach
print("Sau khi loai dong thieu: n =", len(df))

# --- Ngoai lai da bien (khoang cach Mahalanobis noi nhom) ---
def phan_du(data):
    """Tru trung binh tung vung khoi du lieu"""
    tb = data.groupby("Region")[bien].transform("mean")
    return (data[bien] - tb).values

e = phan_du(df)
S_gop = e.T @ e / (len(df) - g)
D2 = np.sum((e @ np.linalg.inv(S_gop)) * e, axis=1)
nguong = stats.chi2.ppf(0.999, p)
la_ngoai_lai = D2 > nguong

print("\n--- Bang 3.2. Cac quan trac ngoai lai bi loai bo ---")
bang32 = df.loc[la_ngoai_lai, ["ID", "Region"]].copy()
bang32["D2_M"] = D2[la_ngoai_lai].round(2)
bang32["Nguong"] = round(nguong, 2)
print(bang32.to_string(index=False))

df = df[~la_ngoai_lai].reset_index(drop=True)
n = len(df)
print("\nCo mau cuoi cung n =", n)
print(df["Region"].value_counts().reindex(vung))
df.to_csv("data_clean.csv", index=False, encoding="utf-8-sig")

# =========================================================
# 3.2 DAC TRUNG MAU
# =========================================================
x_bar = df[bien].mean()
S = df[bien].cov()
R = df[bien].corr()

print("\n--- Bang 3.3. Trung binh (do lech chuan) theo vung ---")
bang33 = pd.DataFrame(index=bien)
bang33["Chung"] = [f"{x_bar[b]:.3f} ({df[b].std():.3f})" for b in bien]
for v in vung:
    nhom = df[df.Region == v][bien]
    bang33[v] = [f"{nhom[b].mean():.3f} ({nhom[b].std():.3f})" for b in bien]
print(bang33)

print("\n--- Bang 3.4. Ma tran hiep phuong sai mau S ---")
print(S.round(4))
print("\n--- Bang 3.5. Ma tran tuong quan mau R ---")
print(R.round(3))

print("\nPhuong sai tong quat |S| =", np.linalg.det(S))
print("ln|S| =", round(np.log(np.linalg.det(S)), 3))
print("Tong phuong sai tr(S) =", round(np.trace(S), 4))
print("Dinh thuc |R| =", round(np.linalg.det(R), 4))

# =========================================================
# 3.3 KIEM TRA GIA DINH
# =========================================================
# --- Bang 3.6: kiem dinh Mardia ---
def mardia(x):
    k = len(x)
    z = x - x.mean(axis=0)
    Sn = z.T @ z / k
    G = z @ np.linalg.inv(Sn) @ z.T
    b1 = np.sum(G ** 3) / k ** 2
    b2 = np.sum(np.diag(G) ** 2) / k
    chi2 = k * b1 / 6
    bac = p * (p + 1) * (p + 2) / 6              # = 56
    p_lech = stats.chi2.sf(chi2, bac)
    z_nhon = (b2 - p * (p + 2)) / np.sqrt(8 * p * (p + 2) / k)
    p_nhon = 2 * stats.norm.sf(abs(z_nhon))
    return [k, b1, chi2, p_lech, b2, z_nhon, p_nhon]

print("\n--- Bang 3.6. Kiem dinh chuan da bien cua Mardia ---")
dong = []
for v in vung:
    dong.append([v] + mardia(df[df.Region == v][bien].values))
dong.append(["Phan du gop"] + mardia(phan_du(df)))
bang36 = pd.DataFrame(dong, columns=["Nhom", "n", "b1p", "chi2(df=56)",
                                     "p_lech", "b2p", "z", "p_nhon"])
print(bang36.round(3).to_string(index=False))

# Shapiro-Wilk va Levene (de ghi trong bai)
print("\nShapiro-Wilk tren phan du (p-value):")
e = phan_du(df)
for i, b in enumerate(bien):
    print("  ", b, round(stats.shapiro(e[:, i])[1], 3))
print("Levene (p-value):")
for b in bien:
    cac_nhom = [df[df.Region == v][b] for v in vung]
    print("  ", b, round(stats.levene(*cac_nhom, center="median")[1], 3))

# --- Bang 3.7: Box's M ---
ni = df.groupby("Region").size().reindex(vung).values
nu = n - g
E = np.zeros((p, p))
tong_log = 0
for v in vung:
    nhom = df[df.Region == v][bien]
    Si = nhom.cov().values
    E += (len(nhom) - 1) * Si
    tong_log += (len(nhom) - 1) * np.log(np.linalg.det(Si))
Sp = E / nu
M = nu * np.log(np.linalg.det(Sp)) - tong_log
c = (np.sum(1 / (ni - 1)) - 1 / nu) * (2 * p**2 + 3 * p - 1) / (6 * (p + 1) * (g - 1))
chi2_box = (1 - c) * M
df_box = p * (p + 1) * (g - 1) / 2
p_box = stats.chi2.sf(chi2_box, df_box)
print("\n--- Bang 3.7. Kiem dinh Box's M ---")
print("M = %.3f | c = %.4f | chi2 = %.3f | df = %d | p = %.4f"
      % (M, c, chi2_box, df_box, p_box))

# Hinh 3.1: do thi Q-Q cua khoang cach Mahalanobis
D2_pd = np.sum((e @ np.linalg.inv(Sp)) * e, axis=1)
ly_thuyet = stats.chi2.ppf((np.arange(1, n + 1) - 0.5) / n, p)
print("He so tuong quan cua do thi Q-Q:",
      round(np.corrcoef(np.sort(D2_pd), ly_thuyet)[0, 1], 4))
plt.figure(figsize=(5.4, 4.6))
plt.scatter(ly_thuyet, np.sort(D2_pd), s=10, color="#2471a3")
mx = max(ly_thuyet.max(), D2_pd.max())
plt.plot([0, mx], [0, mx], "r--")
plt.xlabel("Phân vị lý thuyết $\\chi^2_6$")
plt.ylabel("$D^2_M$ quan sát")
plt.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("fig/Hinh_3_1_QQ.png", dpi=170)
plt.close()

# =========================================================
# 3.4 THUC THI MANOVA
# =========================================================
H = np.zeros((p, p))
E = np.zeros((p, p))
for v in vung:
    nhom = df[df.Region == v][bien]
    d = (nhom.mean() - x_bar).values.reshape(-1, 1)
    H += len(nhom) * (d @ d.T)
    z = (nhom - nhom.mean()).values
    E += z.T @ z

print("\n--- Bang 3.8. Ma tran H (giua nhom) ---")
print(pd.DataFrame(H, index=bien, columns=bien).round(3))
print("\n--- Bang 3.9. Ma tran E (trong nhom) ---")
print(pd.DataFrame(E, index=bien, columns=bien).round(3))

T = (df[bien].values - x_bar.values)
print("Sai so lon nhat cua T - (H + E):", np.abs(T.T @ T - (H + E)).max())

lam = np.sort(np.linalg.eigvals(np.linalg.solve(E, H)).real)[::-1]
q = g - 1

# Wilks' Lambda + xap xi F cua Rao
wilks = np.linalg.det(E) / np.linalg.det(H + E)
s = np.sqrt((p**2 * q**2 - 4) / (p**2 + q**2 - 5))
m = nu - (p - q + 1) / 2
df1 = p * q
df2 = m * s - (p * q - 2) / 2
F_wilks = (1 - wilks ** (1 / s)) / wilks ** (1 / s) * df2 / df1
p_wilks = stats.f.sf(F_wilks, df1, df2)
F_crit = stats.f.ppf(1 - alpha, df1, df2)

print("\n--- Bang 3.10. Cac dai luong trung gian khi tinh Wilks ---")
print("|E| = %.3e | |H+E| = %.3e" % (np.linalg.det(E), np.linalg.det(H + E)))
print("Lambda* = %.5f" % wilks)
print("s = %.4f | m = %.1f | df1 = %d | df2 = %.2f" % (s, m, df1, df2))
print("F quan sat = %.3f | F toi han = %.4f | p = %.3g" % (F_wilks, F_crit, p_wilks))
print("Tri rieng cua E^-1 H:", lam[:3].round(4))
print("% phan tan:", (lam[:3] / lam.sum() * 100).round(2))

# =========================================================
# 4.1 KET LUAN GIA THUYET
# =========================================================
# Pillai
V = np.sum(lam / (1 + lam))
s2 = min(p, q)
m2 = (abs(p - q) - 1) / 2
n2 = (nu - p - 1) / 2
df1_p = s2 * (2 * m2 + s2 + 1)
df2_p = s2 * (2 * n2 + s2 + 1)
F_pillai = (2 * n2 + s2 + 1) / (2 * m2 + s2 + 1) * V / (s2 - V)
p_pillai = stats.f.sf(F_pillai, df1_p, df2_p)
# Hotelling-Lawley
U = lam.sum()
df1_h = s2 * (2 * m2 + s2 + 1)
df2_h = 2 * (s2 * n2 + 1)
F_hl = df2_h / df1_h * U / s2
p_hl = stats.f.sf(F_hl, df1_h, df2_h)
# Roy
dm = max(p, q)
F_roy = lam[0] * (nu - dm + q) / dm
p_roy = stats.f.sf(F_roy, dm, nu - dm + q)

print("\n--- Bang 4.1. Ket qua MANOVA ---")
bang41 = pd.DataFrame({
    "Tieu chuan": ["Wilks", "Pillai", "Hotelling-Lawley", "Roy"],
    "Gia tri": [wilks, V, U, lam[0]],
    "F": [F_wilks, F_pillai, F_hl, F_roy],
    "df1": [df1, df1_p, df1_h, dm],
    "df2": [df2, df2_p, df2_h, nu - dm + q],
    "p-value": [p_wilks, p_pillai, p_hl, p_roy]})
print(bang41.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
chi2_bartlett = -(nu - (p - q + 1) / 2) * np.log(wilks)
print("Bartlett chi2 = %.2f (df = %d)" % (chi2_bartlett, p * q))
print("Partial eta^2 (Wilks) = %.3f | (Pillai) = %.3f" % (1 - wilks ** (1 / s), V / s2))
print("=> Bac bo H0" if p_wilks < alpha else "=> Khong bac bo H0")

# --- Bang 4.2: ANOVA tung bien ---
print("\n--- Bang 4.2. ANOVA tung bien (alpha' = %.4f) ---" % (alpha / p))
dong = []
for b in bien:
    cac_nhom = [df[df.Region == v][b] for v in vung]
    F, pv = stats.f_oneway(*cac_nhom)
    ssb = sum(len(x) * (x.mean() - df[b].mean()) ** 2 for x in cac_nhom)
    sst = ((df[b] - df[b].mean()) ** 2).sum()
    dong.append([b, F, pv, ssb / sst, "Khac biet" if pv < alpha / p else "Khong"])
print(pd.DataFrame(dong, columns=["Bien", "F(3;%d)" % nu, "p", "eta2", "Ket luan"])
      .to_string(index=False, float_format=lambda x: f"{x:.4g}"))

# --- Bang 4.3: Hotelling T2 theo cap ---
print("\n--- Bang 4.3. Hotelling T2 theo cap (Bonferroni) ---")
so_cap = g * (g - 1) // 2
dong = []
for i in range(g):
    for j in range(i + 1, g):
        a = df[df.Region == vung[i]][bien]
        b = df[df.Region == vung[j]][bien]
        n1, n2_ = len(a), len(b)
        S_chung = ((n1 - 1) * a.cov() + (n2_ - 1) * b.cov()) / (n1 + n2_ - 2)
        d = (a.mean() - b.mean()).values
        T2 = n1 * n2_ / (n1 + n2_) * d @ np.linalg.solve(S_chung, d)
        F = (n1 + n2_ - p - 1) / (p * (n1 + n2_ - 2)) * T2
        pv = stats.f.sf(F, p, n1 + n2_ - p - 1)
        dong.append([vung[i] + " - " + vung[j], T2, F, n1 + n2_ - p - 1, pv,
                     min(1, pv * so_cap)])
print(pd.DataFrame(dong, columns=["Cap vung", "T2", "F", "df2", "p", "p_Bonferroni"])
      .to_string(index=False, float_format=lambda x: f"{x:.4g}"))

# --- Bang 4.4: bien chinh tac ---
tri_rieng, vec = np.linalg.eig(np.linalg.solve(E, H))
thu_tu = np.argsort(-tri_rieng.real)
vec = vec[:, thu_tu].real
sd_trong = np.sqrt(np.diag(E / nu))
for k in range(p):                                  # chuan hoa a' Sp a = 1
    vec[:, k] = vec[:, k] / np.sqrt(vec[:, k] @ (E / nu) @ vec[:, k])
he_so = vec[:, :3] * sd_trong.reshape(-1, 1)        # he so chuan hoa
print("\n--- Bang 4.4. He so chinh tac chuan hoa ---")
print(pd.DataFrame(he_so, index=bien, columns=["CAN1", "CAN2", "CAN3"]).round(3))
print("Tuong quan chinh tac:", np.sqrt(lam[:3] / (1 + lam[:3])).round(3))
can = (df[bien].values - x_bar.values) @ vec[:, :2]
print("Toa do trung binh cua tung vung tren CAN1, CAN2:")
for v in vung:
    print("  ", v, can[(df.Region == v).values].mean(axis=0).round(2))

# =========================================================
# 4.2 TRUC QUAN HOA
# =========================================================
def ve_elip_phan_tan(ax, x, mau_ve):
    """Elip chua 95% quan trac"""
    tam = x.mean(axis=0)
    tr, vc = np.linalg.eigh(np.cov(x.T))
    goc = np.degrees(np.arctan2(vc[1, 1], vc[0, 1]))
    r = np.sqrt(stats.chi2.ppf(0.95, 2))
    ax.add_patch(Ellipse(tam, 2 * r * np.sqrt(tr[1]), 2 * r * np.sqrt(tr[0]),
                         angle=goc, fill=False, ec=mau_ve, lw=1.8))

def ve_elip_trung_binh(ax, x, mau_ve):
    """Elip tin cay 95% cua vector trung binh"""
    k = len(x)
    tam = x.mean(axis=0)
    tr, vc = np.linalg.eigh(np.cov(x.T))
    goc = np.degrees(np.arctan2(vc[1, 1], vc[0, 1]))
    c2 = 2 * (k - 1) / (k - 2) * stats.f.ppf(0.95, 2, k - 2) / k
    ax.add_patch(Ellipse(tam, 2 * np.sqrt(c2 * tr[1]), 2 * np.sqrt(c2 * tr[0]),
                         angle=goc, fc=mau_ve, alpha=0.35, ec=mau_ve))

# Hinh 4.1: boxplot
fig, ax = plt.subplots(2, 3, figsize=(10, 6))
for a, b in zip(ax.ravel(), bien):
    sns.boxplot(data=df, x="Region", y=b, order=vung, hue="Region",
                palette=mau, legend=False, ax=a, linewidth=1, fliersize=3)
    a.set_title(b)
    a.set_xlabel("")
    a.set_ylabel("")
    a.tick_params(axis="x", labelsize=8, rotation=15)
plt.tight_layout()
plt.savefig("fig/Hinh_4_1_Boxplot.png", dpi=170)
plt.close()

# Hinh 4.2: heatmap (mau chung va trong nhom)
dd = np.sqrt(np.diag(Sp))
R_trong = pd.DataFrame(Sp / np.outer(dd, dd), index=bien, columns=bien)
fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.6))
for a, ma_tran, tieu_de in zip(ax, [R, R_trong], ["Tương quan mẫu chung R", "Tương quan trong nhóm"]):
    sns.heatmap(ma_tran, annot=True, fmt=".2f", cmap="RdBu_r", vmin=-1, vmax=1,
                ax=a, cbar=False, square=True, annot_kws={"size": 8})
    a.set_title(tieu_de)
plt.tight_layout()
plt.savefig("fig/Hinh_4_2_Heatmap.png", dpi=170)
plt.close()

# Hinh 4.3: pairplot
pg = sns.pairplot(df, vars=bien, hue="Region", hue_order=vung, palette=mau,
                  corner=True, plot_kws=dict(s=10, alpha=0.6, linewidth=0),
                  diag_kind="kde", height=1.45)
pg.savefig("fig/Hinh_4_3_Pairplot.png", dpi=140)
plt.close("all")

# Hinh 4.4: elip phan tan va elip tin cay trung binh
fig, ax = plt.subplots(1, 2, figsize=(11, 4.8))
for a, (bx, by) in zip(ax, [("Fragrance", "Aftertaste"), ("Caffeine", "pH")]):
    for v in vung:
        x = df[df.Region == v][[bx, by]].values
        a.scatter(x[:, 0], x[:, 1], s=9, alpha=0.45, color=mau[v], label=v)
        ve_elip_phan_tan(a, x, mau[v])
        ve_elip_trung_binh(a, x, mau[v])
        a.plot(*x.mean(axis=0), "k+", ms=8)
    a.set_xlabel(bx)
    a.set_ylabel(by)
    a.grid(alpha=0.3)
ax[0].legend(fontsize=8, loc="upper left")
plt.tight_layout()
plt.savefig("fig/Hinh_4_4_Elip.png", dpi=170)
plt.close()

# Hinh 4.5: mat phang chinh tac
plt.figure(figsize=(6.6, 5.2))
ax = plt.gca()
for v in vung:
    z = can[(df.Region == v).values]
    ax.scatter(z[:, 0], z[:, 1], s=10, alpha=0.45, color=mau[v], label=v)
    ve_elip_phan_tan(ax, z, mau[v])
    ve_elip_trung_binh(ax, z, mau[v])
    ax.plot(*z.mean(axis=0), "k+", ms=9)
pt = lam[:2] / lam.sum() * 100
ax.set_xlabel("Biến chính tắc 1 (%.1f%% phân tán giữa nhóm)" % pt[0])
ax.set_ylabel("Biến chính tắc 2 (%.1f%%)" % pt[1])
ax.legend(fontsize=8)
ax.grid(alpha=0.3)
ax.autoscale_view()
ax.set_aspect("equal", "datalim")
plt.tight_layout()
plt.savefig("fig/Hinh_4_5_Canonical.png", dpi=170)
plt.close()

print("\nHoan thanh! Hinh luu trong thu muc fig/, du lieu sach luu o data_clean.csv")
