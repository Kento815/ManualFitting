# ManualFitting — Si ナノ粒子 吸光度スペクトルのマニュアルフィッティング

シリコンナノ粒子（Si NP）の吸光度スペクトルを、**粒径（平均径）と CV を手で入力しながら**
理論スペクトル（Mie 散乱）と重ねて確認し、溶液中の（数）濃度を見積もるツールです。

ワークフロー:

1. 実験データ（吸光度）を読み込む
2. 実験データをノーマライズ
3. 計算する平均粒径と CV（変動係数）を手入力
4. [PyMieScatt](https://pymiescatt.readthedocs.io/) で消光（Extinction）スペクトルを計算
5. 計算スペクトルと実験スペクトル（ノーマライズ）を重ねてプロット
6. 実験溶液の数濃度・質量濃度などを計算

粒径と CV を変えながら何度でも試せる対話ループになっています。

---

## 動作環境
- Python 3.9 以上
- 依存パッケージ: `numpy`, `pandas`, `scipy`, `matplotlib`, `PyMieScatt`

## セットアップ

```bash
git clone <このリポジトリの URL>
cd ManualFitting
pip install -r requirements.txt
```

> Anaconda を使う場合は base 環境などで `pip install PyMieScatt` しておけば
> 他のパッケージは標準で入っています。

## 使い方

```bash
python manual_fitting.py
```

実行すると対話的に以下を聞かれます。

1. **測定ファイルの選択** … `data/` 内のファイル一覧から番号で選択
2. **波長範囲** … 計算・表示する範囲（未入力なら 300–900 nm。`1300` 等まで拡張可）
3. **希釈倍率** … 原液の何倍に希釈したか（濃度を原液換算するため。未入力なら 1）
4. **平均粒径 [nm]** と **CV [%]** … これを変えながら繰り返しフィッティング（`q` で終了）

各試行ごとに、重ねプロット・スペクトル CSV・結果テキストが `output/` に保存されます。

### 出力されるファイル（`output/`）
- `<name>_D<粒径>_CV<CV>.png` … 測定とシミュレーションの重ねプロット
- `<name>_D<粒径>_CV<CV>.csv` … ノーマライズ済みスペクトル（測定・計算）
- `<name>_D<粒径>_CV<CV>.txt` … その試行の結果（粒径・CV・濃度など）
- `<name>_results_log.txt` … 同じ測定ファイルの全試行を追記した累積ログ

### 計算される濃度（希釈倍率を反映した原液換算）
- 数濃度 [particles/mL, ×10⁹/mL]
- 質量濃度 [µg/mL]
- 体積濃度 [cm³/mL]
- 断面積濃度 [cm²/mL]（幾何断面積 πd²/4 の総和）
- 表面積濃度 [cm²/mL]（球の表面積 πd² の総和）

数濃度は Lambert–Beer 則 `A = N · Cext · L · log₁₀(e)` から求めています
（`A`: ピーク吸光度、`Cext`: 1 粒子あたりの消光断面積、`L`: 光路長）。

---

## 設定の変更

`manual_fitting.py` 冒頭の設定ブロックで変更できます。

| 変数 | 意味 | デフォルト |
|------|------|-----------|
| `MATERIAL_FILE` | Si の屈折率データ | `material/Si_Palik.csv`（~300–2000 nm） |
| `MEDIUM` | 媒質の屈折率 | `1.33`（水 / メタノール） |
| `MIN_WL`, `MAX_WL` | 波長範囲のデフォルト | `300`, `900`（実行時に変更可） |
| `MIN_DIA`, `MAX_DIA` | データベースを作る粒径範囲 | `1`, `300` nm |
| `PATH_LENGTH_CM` | 光路長 | `1.0` cm |
| `MATERIAL_DENSITY` | 粒子の密度 | `2.33` g/cm³（Si） |

`MATERIAL_FILE` を `material/Si_Franta.csv` にすると ~31–996 nm の Franta データを使えます
（1000 nm 以上は計算できません）。

## フォルダ構成

```
ManualFitting/
├── manual_fitting.py     メインスクリプト
├── requirements.txt
├── material/             Si の屈折率 (n,k) データ
│   ├── Si_Palik.csv      ~300–2000 nm
│   └── Si_Franta.csv     ~31–996 nm
├── database/             計算済み Mie 消光断面積（同梱。初回計算を省略できる）
├── data/                 測定吸光度ファイルを置く場所（サンプル同梱）
└── output/               実行結果（各自のローカルで生成）
```

## Mie データベースについて

`database/` には粒径ごとの消光断面積を計算済みの CSV を同梱しています。
- 同じ波長・粒径範囲なら **PyMieScatt の計算（数分）を待たずに即実行**できます。
- 範囲を変えると初回のみ PyMieScatt で再計算し、`database/` にキャッシュされます
  （この場合 PyMieScatt のインストールが必要です）。

ファイル名は `Cext_Si_host<媒質屈折率>_<波長範囲>_<粒径範囲>.csv` の形式です。

## 屈折率データの出典
- Si の光学定数は文献値（Palik / Franta）に基づきます。研究で使用する際は元データの出典を確認してください。

## ライセンス
コードは MIT License です（`LICENSE` を参照）。
屈折率データ（`material/`）は各文献に由来するため、利用条件は元の出典に従ってください。
