# bh-raytracer

シュヴァルツシルト・ブラックホール時空における一般相対論的レイトレーシングの C++ / OpenMP 実装です。球対称性を利用し、光線の軌道を衝突パラメータ $`b`$ で引ける標準軌道表として事前計算することで、ピクセルごとの測地線積分を表引きと補間へ置き換えています。

![標準軌道表方式で描画したブラックホールと降着円盤](docs/assets/example-4k.png)

*実行例: 3840×2160、標準軌道表方式（`--mode table`）、カメラ位置 $`(0,-10,1)`$、原点注視、水平画角60°。画像をクリックすると原寸で表示されます。*

## 特徴

- **物理モデル**: 幾何学単位系（$`c = 1, G = 1, r_g = 2GM/c^2 = 1`$）におけるシュヴァルツシルト計量の零測地線
- **標準軌道表**: 上限半径 $`R_{\max}=30`$ から内向きに積分した標準軌道を、衝突パラメータ $`b`$ のみで参照
- **弱場近似とフォールバック**: $`b`$ が表の上限を超える光線には弱場1次摂動解を適用し、表で扱えない光線は RK4 積分へフォールバック
- **降着円盤**: $`r \in [3r_g, 8r_g]`$ の発光円盤を描画。軌道表方式では赤道面を横切る位置で判定し、RK4 方式では半厚み $`|z| < 0.05`$ の板として判定
- **並列化・出力**: OpenMP による並列描画、libpng による 8-bit RGB PNG 出力

## 依存環境

- C++17 対応コンパイラ（GCC / Clang 等）
- CMake 3.16 以上
- OpenMP
- libpng（および zlib）

Ubuntu / Debian 環境でのインストール例:

```bash
sudo apt install build-essential cmake libpng-dev
```

## ビルドと実行

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/bh_raytracer output.png
```

引数を省略した場合は、標準軌道表方式で 1000×1000 の `output.png` をカレントディレクトリへ出力します。

冒頭の 4K 画像は次のコマンドで生成できます。

```bash
./build/bh_raytracer --mode table --width 3840 --height 2160 example-4k.png
```

### 描画モード

| モード | 内容 |
|---|---|
| `table` | 標準軌道表、弱場近似、必要に応じた RK4 フォールバックで描画する高速方式（既定） |
| `rk4` | ピクセルごとに測地線を RK4 積分する従来方式 |
| `benchmark` | `rk4` と `table` の両方を実行し、描画時間と画像差分を表示 |

`benchmark` では、指定した出力名をもとに `_rk4` と `_table` のサフィックスを付けた2枚の PNG を生成します。例えば `output.png` を指定すると、`output_rk4.png` と `output_table.png` が出力されます。

```bash
./build/bh_raytracer --mode benchmark --width 400 --height 400 output.png
```

### 主なオプション

| オプション | 意味 | 既定値 |
|---|---|---|
| `--mode <table\|rk4\|benchmark>` | 描画モード | `table` |
| `--width <W>` | 画像の横ピクセル数 | `1000` |
| `--height <H>` | 画像の縦ピクセル数 | `1000` |
| `--camera <X> <Y> <Z>` | カメラ位置 | `0 -10 1` |
| `--lookat <X> <Y> <Z>` | 注視点 | `0 0 0` |
| `--roll <DEG>` | カメラロール角（度） | `0` |
| `--output <PATH>` | 出力 PNG のパス | `output.png` |
| `--help` | ヘルプを表示 | ― |

出力パスは、オプションを使わず位置引数として渡すこともできます。

## 実行結果とベンチマーク

以下は 2026-12-30 に、AMD EPYC 9D25（4論理CPUが見える環境）、Ubuntu 24.04、GCC 13.3、Release ビルドで測定した参考値です。実行環境によって大きく変わるため、絶対値よりも方式間の傾向を見るための数値として扱ってください。

### 4K 画像（標準軌道表方式）

3840×2160、カメラ位置 $`(0,-10,1)`$、原点注視、水平画角60°で3回実行した中央値です。

| 項目 | 時間 |
|---|---:|
| 標準軌道表の生成（840軌道） | 24.6 ms |
| 描画 | 1,718.7 ms |
| 合計 | 1,743.3 ms |

4K では RK4 方式との比較は行っていません。ピクセル数が多いため、従来方式では非常に長い時間がかかる可能性があります。

### 400×400 での方式比較

同じ環境で `--mode benchmark --width 400 --height 400` を実行した結果です。

| 方式 | 時間 |
|---|---:|
| RK4 描画 | 112,948 ms |
| 標準軌道表の生成 | 22.9 ms |
| 標準軌道表方式の描画 | 12.1 ms |
| 標準軌道表方式の合計 | 35.1 ms |

画像差分は、完全一致ピクセル 99.4031%、平均絶対差 $`0.7063/255`$ でした。差分の主因は、軌道表方式と RK4 方式で降着円盤の厚みモデルが異なることです。

なお、RK4 方式は高速化を詰めた実装ではないため、この倍率そのものを一般的な性能主張として使うことは想定していません。中心にあるのは、球対称性により軌道の種類を衝突パラメータ $`b`$ で整理し、ピクセルごとの積分を事前計算と表引きへ置き換えた点です。詳しくは [最適化法の記録](docs/optimization-notes.md) を参照してください。

## ディレクトリ構成

```text
bh-raytracer/
├── CMakeLists.txt
├── include/bh/
│   ├── Config.h                 # シーン・積分器・カメラ・軌道表の設定
│   ├── ConfigValidator.h        # 設定値の検証
│   ├── Constants.h              # 数学・物理の不変定数
│   ├── io/ImageWriter.h         # libpng PNG 出力
│   ├── math/Vec3.h              # 3次元ベクトル・RGB色
│   ├── physics/
│   │   ├── Ray.h                # RK4 測地線追跡
│   │   ├── StandardOrbit.h      # 標準軌道データ
│   │   ├── GeodesicTable.h      # 標準軌道表
│   │   ├── TrajectoryEvaluator.h # 光線ごとの軌跡評価
│   │   └── EvaluatedTrajectory.h # 評価済み軌跡ハンドル
│   └── render/SceneTracer.h     # 降着円盤交差と結末の判定
├── src/
│   ├── main.cpp                 # CLI・カメラ・レンダリングループ
│   ├── ConfigValidator.cpp
│   ├── io/ImageWriter.cpp
│   ├── math/Vec3.cpp
│   ├── physics/
│   │   ├── Ray.cpp
│   │   ├── StandardOrbit.cpp
│   │   ├── GeodesicTable.cpp
│   │   ├── TrajectoryEvaluator.cpp
│   │   └── EvaluatedTrajectory.cpp
│   └── render/SceneTracer.cpp
└── docs/
    ├── assets/example-4k.png    # README 用の実行例
    ├── architecture.md          # 設計詳細・物理モデルの仕様
    ├── optimization-notes.md    # 軌道表最適化法の技術記録
    └── CHANGELOG.md             # 変更履歴
```

## ドキュメント

- [アーキテクチャと設計方針](docs/architecture.md): 現在の構成、データの流れ、物理モデルと判定方法
- [最適化法の記録](docs/optimization-notes.md): 標準軌道表に至った発想、試作結果、弱場近似との関係
- [変更履歴 (CHANGELOG)](docs/CHANGELOG.md)

## ロードマップ

- [x] **Phase 1** ([#1](https://github.com/Ono1020/bh-raytracer/issues/1)): CMake 移行・ファイル構成整理・PNG 出力対応・設定構造体リファクタリング
- [x] **Phase 2** ([#2](https://github.com/Ono1020/bh-raytracer/issues/2)): 標準軌道表、弱場近似、層分離、`benchmark` モード
- [ ] **Phase 3** ([#3](https://github.com/Ono1020/bh-raytracer/issues/3)): 背景切り替え（黒・市松/グリッド・星空）と出力ファイル自動生成
- [ ] **Phase 4** ([#4](https://github.com/Ono1020/bh-raytracer/issues/4)): CTest 単体テストの追加と精度・速度ベンチマーク検証
