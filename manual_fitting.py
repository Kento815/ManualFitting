# -*- coding: utf-8 -*-
"""
Manual fitting of silicon-nanoparticle (Si NP) absorbance spectra.

ワークフロー
  1. 実験データ(吸光度)を読み込む
  2. 実験データをノーマライズ
  3. 計算する粒径(平均径)と CV を手入力
  4. PyMieScatt で消光(Extinction)スペクトルを計算
  5. 計算スペクトルと実験スペクトル(ノーマライズ)を重ねてプロット
  6. 実験溶液の(数)濃度を計算

参考: ../吸光度フィッテイング/_gen_au_db.py
      ../FillingFactor/src/fitting_differential_for_FillingFactor.ipynb
の処理を踏襲しつつ、自動探索ではなく粒径・CV を手で与える "マニュアルフィッティング" に再構成した。

PyMieScatt がインストールされた python(例: anaconda)で実行すること。
"""

import os
import math
import time
import datetime

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import interpolate

import PyMieScatt as ps


# =====================================================================
#  設定 (ここを編集する)
# =====================================================================
BASE_DIR = os.path.dirname(os.path.abspath(__file__))

# 屈折率 n,k データ。Si_Palik.csv は ~299.5-2000 nm をカバー(長波長まで計算可)。
#   Si_Franta.csv は ~31-996 nm までなので 1000 nm 以上は計算できない点に注意。
MATERIAL_FILE = os.path.join(BASE_DIR, "material", "Si_Palik.csv")
DATA_DIR      = os.path.join(BASE_DIR, "data")        # 測定吸光度ファイルを置く場所
DATABASE_DIR  = os.path.join(BASE_DIR, "database")    # 計算済み Qext のキャッシュ
OUTPUT_DIR    = os.path.join(BASE_DIR, "output")      # 結果(図・csv)の出力先

MEDIUM        = 1.33     # 媒質の屈折率 (1.33 = 水 / メタノール)
MIN_WL        = 300      # 計算・表示する最小波長 [nm] (実行時に変更可能)
MAX_WL        = 900      # 計算・表示する最大波長 [nm] (実行時に変更可能。例: 1300)
MIN_DIA       = 1        # データベースを作る最小粒径 [nm]
MAX_DIA       = 300      # データベースを作る最大粒径 [nm] (Si NP ~150nm を十分に含む範囲)

PATH_LENGTH_CM   = 1.0   # 光路長 [cm] (標準セル = 1 cm)
MATERIAL_DENSITY = 2.33  # Si の密度 [g/cm^3]
LOG10E           = math.log10(math.e)   # = 0.4342944819 (自然対数 -> 常用対数の換算)
# =====================================================================


# ---------------------------------------------------------------------
#  屈折率データの読み込み (1 nm グリッドへ cubic spline 補間)
#  _gen_au_db.py の spline() を踏襲。ヘッダ行の有無を自動判定する。
# ---------------------------------------------------------------------
def load_refractive_index(file, min_wl, max_wl):
    delimiter = "\t" if file.endswith(".txt") else ","
    with open(file, encoding="utf-8") as fh:
        first_token = fh.readline().split(delimiter)[0].strip()
    try:
        float(first_token)
        skip = 0          # 1 行目からデータ (Si_Franta.csv など)
    except ValueError:
        skip = 1          # 1 行目はヘッダ

    raw = np.loadtxt(file, delimiter=delimiter, comments="%", skiprows=skip)

    data_min, data_max = raw[:, 0].min(), raw[:, 0].max()
    if min_wl < data_min or max_wl > data_max:
        raise ValueError(
            "波長範囲 {}-{} nm が屈折率データの範囲 {:.1f}-{:.1f} nm を超えています。"
            .format(min_wl, max_wl, data_min, data_max))

    grid = np.arange(min_wl, max_wl + 1, 1)
    n = interpolate.interp1d(raw[:, 0], raw[:, 1], kind="cubic")(grid)
    k = interpolate.interp1d(raw[:, 0], raw[:, 2], kind="cubic")(grid)
    k = np.clip(k, 0.0, None)   # NIR の微小な負の k(データ誤差)を 0 に丸める
    return pd.DataFrame({"n": n, "k": k}, index=grid)


# ---------------------------------------------------------------------
#  PyMieScatt で粒径ごとの消光断面積データベースを作成
#  返り値: index=波長[nm], columns=粒径[nm], 値=消光断面積 [cm^2]
#  一度計算したら csv にキャッシュし、次回以降は読み込むだけにする。
# ---------------------------------------------------------------------
def build_extinction_database():
    cache = os.path.join(
        DATABASE_DIR,
        "Cext_Si_host{}_{}-{}nm_{}-{}dia.csv".format(
            MEDIUM, MIN_WL, MAX_WL, MIN_DIA, MAX_DIA))

    if os.path.exists(cache):
        print("既存のデータベースを読み込みます:", os.path.basename(cache))
        return pd.read_csv(cache, index_col=0)

    print("PyMieScatt で消光断面積データベースを計算します ...")
    print("  (粒径 {}-{} nm, 波長 {}-{} nm, 初回のみ数分かかります)"
          .format(MIN_DIA, MAX_DIA, MIN_WL, MAX_WL))
    ri = load_refractive_index(MATERIAL_FILE, MIN_WL, MAX_WL)
    wavelengths = list(range(MIN_WL, MAX_WL + 1))
    diameters = list(range(MIN_DIA, MAX_DIA + 1))

    start = time.time()
    columns = {}
    for d in diameters:
        qext = []
        for wl in wavelengths:
            m = complex(ri["n"][wl], ri["k"][wl])
            qext.append(ps.MieQ(m, wl, d, nMedium=MEDIUM,
                                asDict=True, asCrossSection=False)["Qext"])
        # 消光効率 Qext -> 消光断面積 [cm^2] :  Cext = Qext * pi/4 * d^2
        #   d[nm]^2 = d^2 * 1e-14 cm^2
        columns[d] = np.array(qext) * (math.pi / 4.0) * (d ** 2) * 1e-14
    print("  elapsed_time: {0:.1f} [sec]".format(time.time() - start))

    cext = pd.DataFrame(columns, index=wavelengths)
    cext.index.name = "wavelength"
    cext.to_csv(cache)
    print("  保存しました:", os.path.basename(cache))
    return cext


# ---------------------------------------------------------------------
#  測定吸光度ファイルの読み込み (区切り文字・ヘッダ行を自動判定)
#  返り値: index=波長[nm], 値=吸光度 の Series (波長昇順)
# ---------------------------------------------------------------------
def load_measurement(path):
    rows = []
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            for sep in ("\t", ",", None):     # None = 連続空白
                parts = line.split(sep) if sep else line.split()
                if len(parts) >= 2:
                    try:
                        wl, ab = float(parts[0]), float(parts[1])
                        rows.append((wl, ab))
                    except ValueError:
                        pass                  # ヘッダ行などは無視
                    break
    if not rows:
        raise ValueError("数値データを読み取れませんでした: " + path)
    s = pd.Series({wl: ab for wl, ab in rows}).sort_index()
    s.index.name = "wavelength"
    s.name = "Absorbance"
    return s


# ---------------------------------------------------------------------
#  平均径 mu, 標準偏差 sigma の正規分布(和=1 に規格化)を作る
# ---------------------------------------------------------------------
def normal_distribution(mu, sigma, diameters):
    d = np.asarray(diameters, dtype=float)
    if sigma <= 0:
        w = (np.round(d) == round(mu)).astype(float)   # 単分散
    else:
        w = np.exp(-(d - mu) ** 2 / (2 * sigma ** 2)) / math.sqrt(2 * math.pi * sigma ** 2)
    total = w.sum()
    if total == 0:
        raise ValueError("粒径分布が空です。粒径 {} nm がデータベース範囲 {}-{} nm 内か確認してください。"
                         .format(mu, MIN_DIA, MAX_DIA))
    return w / total


# ---------------------------------------------------------------------
#  粒径分布 -> 1粒子あたりの平均消光断面積スペクトル [cm^2]
#  (cext: build_extinction_database() の出力)
# ---------------------------------------------------------------------
def distribution_to_spectrum(cext, weights):
    return cext.values.dot(weights)        # 波長ごとの加重平均断面積 [cm^2]


# ---------------------------------------------------------------------
#  メイン
# ---------------------------------------------------------------------
def main():
    global MIN_WL, MAX_WL
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # ---- 1. 実験データ(吸光度)を入力 ------------------------------------
    candidates = [f for f in os.listdir(DATA_DIR)
                  if f.lower().endswith((".txt", ".csv", ".asc"))]
    if not candidates:
        raise FileNotFoundError("測定ファイルを {} に置いてください。".format(DATA_DIR))
    print("測定ファイルを選択してください:")
    for i, f in enumerate(candidates):
        print("  [{}] {}".format(i, f))
    sel = input("番号 > ").strip()
    meas_file = candidates[int(sel) if sel else 0]
    name = os.path.splitext(meas_file)[0]
    absorbance = load_measurement(os.path.join(DATA_DIR, meas_file))

    # ---- 表示・計算する波長範囲を入力 ---------------------------------
    # 屈折率データ(Si_Palik.csv)は ~300-2000 nm をカバー。1300 nm 等まで拡張可。
    data_lo, data_hi = float(absorbance.index.min()), float(absorbance.index.max())
    print("\n測定データの波長範囲: {:.0f} - {:.0f} nm".format(data_lo, data_hi))
    lo_in = input("表示・計算する最小波長 [nm] (未入力なら {}) > ".format(MIN_WL)).strip()
    hi_in = input("表示・計算する最大波長 [nm] (未入力なら {}, 例 1300) > ".format(MAX_WL)).strip()
    if lo_in:
        MIN_WL = int(float(lo_in))
    if hi_in:
        MAX_WL = int(float(hi_in))
    if MIN_WL >= MAX_WL:
        raise ValueError("最小波長 < 最大波長 となるように入力してください。")
    print("→ 波長範囲を {}-{} nm に設定しました。".format(MIN_WL, MAX_WL))

    # フィッティング波長範囲に切り出し
    absorbance = absorbance[(absorbance.index >= MIN_WL) & (absorbance.index <= MAX_WL)]
    if absorbance.empty:
        raise ValueError("測定データに {}-{} nm の範囲が含まれていません。".format(MIN_WL, MAX_WL))

    # ---- 2. 実験データをノーマライズ ----------------------------------
    peak_wl  = float(absorbance.idxmax())
    peak_abs = float(absorbance.max())
    measured_norm = absorbance / peak_abs
    print("\n読み込み: {}".format(meas_file))
    print("  ピーク波長 = {:.1f} nm,  ピーク吸光度 = {:.4f}".format(peak_wl, peak_abs))

    # 希釈倍率(濃度計算に使用)
    rate_in = input("\n希釈倍率 (原液の何倍希釈か。未入力なら 1) > ").strip()
    dilution = float(rate_in) if rate_in else 1.0

    # ---- PyMieScatt 消光断面積データベース(粒径ごと)を用意 ------------
    cext = build_extinction_database()
    cext = cext[(cext.index >= MIN_WL) & (cext.index <= MAX_WL)]
    cext.columns = [int(c) for c in cext.columns]
    diameters = list(cext.columns)

    # ---- 3-6 を粒径・CV を変えながら繰り返す --------------------------
    while True:
        print("\n" + "-" * 60)
        d_in = input("計算する平均粒径 [nm] (終了は q) > ").strip()
        if d_in.lower() in ("q", "quit", "exit", ""):
            print("終了します。")
            break
        cv_in = input("CV [%] (sigma/mean*100, 単分散は 0) > ").strip()
        try:
            mu = float(d_in)
            cv = float(cv_in) if cv_in else 0.0
        except ValueError:
            print("数値を入力してください。")
            continue
        sigma = mu * cv / 100.0

        # ---- 4. Extinction を計算 -------------------------------------
        weights = normal_distribution(mu, sigma, diameters)
        spectrum = distribution_to_spectrum(cext, weights)        # [cm^2] / 粒子
        calc = pd.Series(spectrum, index=cext.index)
        calc_norm = calc / calc.max()

        # ---- 6. 濃度を計算 --------------------------------------------
        # 測定ピーク波長における 1粒子あたり消光断面積 [cm^2]
        cext_at_peak = float(calc.reindex([round(peak_wl)]).iloc[0]) \
            if round(peak_wl) in calc.index else float(calc.loc[calc.index[np.argmin(np.abs(calc.index - peak_wl))]])
        # A = N * Cext * L * log10(e)  ->  N [particles/cm^3 = particles/mL]
        N = peak_abs / (cext_at_peak * PATH_LENGTH_CM * LOG10E)
        N_original = N * dilution

        # 1粒子あたりの体積・断面積・表面積(分布平均)
        d_arr = np.asarray(diameters, dtype=float)
        vol_per_particle  = np.sum((math.pi / 6.0) * d_arr ** 3 * 1e-21 * weights)  # [cm^3]
        area_per_particle = np.sum((math.pi / 4.0) * d_arr ** 2 * 1e-14 * weights)  # [cm^2] 断面積 πd^2/4
        surf_per_particle = np.sum(math.pi * d_arr ** 2 * 1e-14 * weights)          # [cm^2] 表面積 πd^2
        mean_d = float(np.sum(d_arr * weights))
        std_d  = float(math.sqrt(np.sum((d_arr - mean_d) ** 2 * weights)))

        weight_con  = N_original * vol_per_particle * MATERIAL_DENSITY * 1e6   # [ug/mL]
        volume_con  = N_original * vol_per_particle                            # [cm^3/mL]
        area_con    = N_original * area_per_particle                          # [cm^2/mL] 断面積濃度
        surface_con = N_original * surf_per_particle                          # [cm^2/mL] 表面積濃度

        # 計算スペクトルが測定をどれだけ再現しているか(規格化スペクトルの MSE)
        merged = pd.concat([measured_norm.rename("meas"),
                            calc_norm.rename("calc")], axis=1).dropna()
        mse = float(((merged["meas"] - merged["calc"]) ** 2).mean())

        # ---- 結果をテキストにまとめる -------------------------------------
        now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        lines = [
            "=== 結果 ({}) ===".format(now),
            "  測定ファイル : {}".format(meas_file),
            "  波長範囲     : {}-{} nm".format(MIN_WL, MAX_WL),
            "  入力         : D_mean = {:.2f} nm,  CV = {:.2f} %  (sigma = {:.2f} nm)"
            .format(mu, cv, sigma),
            "  分布の平均   : {:.2f} nm,  標準偏差 = {:.2f} nm".format(mean_d, std_d),
            "  規格化スペクトル MSE = {:.3e}  (小さいほど一致)".format(mse),
            "  測定ピーク   : {:.1f} nm,  ピーク吸光度 = {:.4f}".format(peak_wl, peak_abs),
            "  Cext(1粒子)  : {:.3e} cm^2  (測定ピーク波長)".format(cext_at_peak),
            "  -- 濃度 (希釈倍率 {:g} 倍を反映 = 原液換算) --".format(dilution),
            "    数濃度     : {:.3e} particles/mL  ( {:.4f} x10^9 /mL )"
            .format(N_original, N_original * 1e-9),
            "    質量濃度   : {:.4f} ug/mL".format(weight_con),
            "    体積濃度   : {:.3e} cm^3/mL".format(volume_con),
            "    断面積濃度 : {:.3e} cm^2/mL  (幾何断面積 pi*d^2/4)".format(area_con),
            "    表面積濃度 : {:.3e} cm^2/mL  (球の表面積 pi*d^2)".format(surface_con),
            "-" * 60,
        ]
        result_text = "\n".join(lines)

        # ---- 結果表示 -------------------------------------------------
        print("\n" + result_text)

        # ---- 結果テキストを保存 (試行ごとの .txt と 累積ログ) --------------
        tag = "{}_D{:.1f}_CV{:.1f}".format(name, mu, cv)
        txt = os.path.join(OUTPUT_DIR, tag + ".txt")
        with open(txt, "w", encoding="utf-8") as fh:
            fh.write(result_text + "\n")
        log = os.path.join(OUTPUT_DIR, name + "_results_log.txt")
        with open(log, "a", encoding="utf-8") as fh:
            fh.write(result_text + "\n")

        # ---- 5. 重ねてプロット ----------------------------------------
        fig, ax = plt.subplots(figsize=(5.6, 5.2), dpi=120)
        ax.plot(measured_norm.index, measured_norm.values, label="Measurement", lw=1.6)
        ax.plot(calc_norm.index, calc_norm.values, label="Simulation", lw=1.6, ls="--")
        ax.set_xlabel("Wavelength (nm)")
        ax.set_ylabel("Extinction (Normalized)")
        ax.set_xlim(MIN_WL, MAX_WL)
        ax.set_ylim(0, 1.15)
        ax.set_title("{}\nD={:.1f} nm, CV={:.1f}%".format(name, mu, cv))
        ax.legend()
        fig.tight_layout()

        png = os.path.join(OUTPUT_DIR, tag + ".png")
        csv = os.path.join(OUTPUT_DIR, tag + ".csv")
        fig.savefig(png)
        merged.rename(columns={"meas": "Measurement_norm",
                               "calc": "Simulation_norm"}).to_csv(csv)
        print("  保存: {} (.png/.csv/.txt), 累積ログ: {}"
              .format(tag, os.path.basename(log)))

        plt.show()      # ウィンドウを閉じると次の入力へ
        plt.close(fig)


if __name__ == "__main__":
    main()
