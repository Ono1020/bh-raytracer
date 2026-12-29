# BHraytracer

シュヴァルツシルト・ブラックホール時空における一般相対論的レイトレーシングの C++ / OpenMP 実装です。  
球対称性を利用した標準軌道表（事前計算テーブル）による高速化と、PNG 画像出力・検証環境を段階的に整備しています。

## 特徴

- **物理モデル**: 幾何学単位系（$c = 1, G = 1, r_g = 2GM/c^2 = 1$）におけるシュヴァルツシルト計量の零測地線積分（RK4）
- **降着円盤**: $r \in [3r_g, 8r_g]$、半厚み $|z| < 0.05$ の発光円盤をレンダリング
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

第1引数を省略した場合はカレントディレクトリに `output.png` を出力します。

## ディレクトリ構成

```text
bh-raytracer/
├── CMakeLists.txt
├── include/bh/
│   ├── Config.h             # SceneConfig / IntegratorConfig / CameraConfig
│   ├── Constants.h          # 数学・物理の不変定数 (bh::constants)
│   ├── io/ImageWriter.h     # libpng PNG 出力
│   ├── math/Vec3.h          # 3次元ベクトル・RGB色
│   └── physics/Ray.h        # RK4 測地線追跡
├── src/
│   ├── main.cpp             # ピンホールカメラ・レンダリングループ
│   ├── io/ImageWriter.cpp
│   ├── math/Vec3.cpp
│   └── physics/Ray.cpp
└── docs/
    ├── architecture.md      # 設計詳細・物理モデルの仕様
    ├── optimization-notes.md# 軌道表最適化法の技術記録
    └── CHANGELOG.md         # 変更履歴
```

## ドキュメント

- [アーキテクチャと設計方針](docs/architecture.md)
- [BHraytracer 最適化法の記録](docs/optimization-notes.md)
- [変更履歴 (CHANGELOG)](docs/CHANGELOG.md)

## ロードマップ

- **Phase 1** ([#1](https://github.com/Ono1020/bh-raytracer/issues/1)): CMake 移行・ファイル構成整理・PNG 出力対応・設定構造体リファクタリング
- **Phase 2** ([#2](https://github.com/Ono1020/bh-raytracer/issues/2)): 標準軌道表（`GeodesicTable`）と軌道表トレーサー（`TableTracer`）による高速化実装
- **Phase 3** ([#3](https://github.com/Ono1020/bh-raytracer/issues/3)): 背景切り替え（黒・市松/グリッド・星空）と出力ファイル自動生成
- **Phase 4** ([#4](https://github.com/Ono1020/bh-raytracer/issues/4)): CTest 単体テストの追加と精度・速度ベンチマーク検証
