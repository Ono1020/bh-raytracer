# BHraytracer アーキテクチャと設計方針

## 1. ディレクトリ構成

```text
bh-raytracer/
├── CMakeLists.txt
├── README.md
├── docs/
│   ├── CHANGELOG.md
│   ├── architecture.md
│   └── optimization-notes.md
├── include/bh/
│   ├── Config.h             # シーン・積分器・カメラの設定構造体
│   ├── Constants.h          # 数学・物理の不変定数 (bh::constants)
│   ├── io/
│   │   └── ImageWriter.h    # libpng による 8-bit RGB PNG 出力
│   ├── math/
│   │   └── Vec3.h           # 3次元ベクトル・RGB色クラス
│   └── physics/
│       └── Ray.h            # 球座標 RK4 によるシュヴァルツシルト零測地線追跡
└── src/
    ├── main.cpp             # ピンホールカメラ・OpenMP レンダリングループ
    ├── io/ImageWriter.cpp
    ├── math/Vec3.cpp
    └── physics/Ray.cpp
```

## 2. CMake ターゲット構成

- **`bh_core`**（STATIC ライブラリ）
  - ソース: `src/math/Vec3.cpp`, `src/physics/Ray.cpp`, `src/io/ImageWriter.cpp`
  - インクルードパス: `include/`（`PUBLIC`）
  - 依存ライブラリ: `PNG::PNG`（`PUBLIC`）
  - コンパイルオプション: `-Wall -Wextra`、Release 時は `-O3`
- **`bh_raytracer`**（実行ファイル）
  - ソース: `src/main.cpp`
  - リンク: `bh_core`, `OpenMP::OpenMP_CXX`
- **CTest**: `include(CTest)` により単体テスト追加の土台を用意済み（Phase 4 で `tests/` を追加予定）

## 3. 名前空間と設定構造体の設計

- すべてのシンボルは `namespace bh`（不変定数は `bh::constants`）に配置し、グローバル名前空間の汚染を防止している。
- `include/bh/Constants.h` には不変の数学定数（`kPi`）のみを置く。
- `include/bh/Config.h` には実行時・テスト時に変更し得る設定を3つの構造体として分離している。
  - `SceneConfig`: `rBH = 1.0`, `worldSize = 30.0`, `rAccretionIn = 3.0`, `rAccretionOut = 8.0`, `thicknessTheta = 0.05`
  - `IntegratorConfig`: `dLambda = 0.01`, `maxRk4Steps = 200000`
  - `CameraConfig`: `position`, `lookAt`, `vup`, `focalLength`, `fovDeg`, `imageWidth`, `imageHeight`
- `Ray` は `SceneConfig` と `IntegratorConfig` を値保持するため、デフォルト引数で一時オブジェクトを渡しても安全であり、単体テストやフォールバック時に条件を柔軟に切り替えられる。

## 4. 物理モデルと既存 RK4 実装の仕様

- **単位系**: 幾何学単位系（$c = 1, G = 1$）とし、シュワルツシルト半径 $r_g = 2GM/c^2$ を `rBH = 1.0` としている。
- **カメラ投影**: 既存互換性のため、光線の始点は `camera.position` ではなくピンホール位置 `camera.position - camera.focalLength * cameraDir` としている。
- **RK4 ステップ内の計量評価**: `Ray::update()` では既存ベースラインとの数値一致を保つため、`f_ = 1 - rBH / r_` および `cdt_ = E_ / f_` をステップ開始時の `r_` で固定して RK4 の `k1〜k4` を評価している。
- **降着円盤判定（RK4版）**: `r >= rAccretionIn && r <= rAccretionOut` かつ赤道面からの高さ `|z| < thicknessTheta` でヒット判定する。

## 5. 開発ロードマップ

1. **Phase 1（完了）**: CMake 化、`include/bh/`・`src/` 分離、libpng PNG 出力、コメント充実化、`namespace bh` と `Config.h` / `Constants.h` 整理。
2. **Phase 2（次期）**: 標準軌道表（`GeodesicTable`：上限半径 $R_{\max}$ から内向き積分した $b$ のみの表）と `TableTracer` の実装、CLI オプション（`--mode rk4|table` 等）の統合。
   - 小 $b$ 領域の空間解像度を確保するため、$|\Delta r / r| \lesssim 0.01$ を保証する適応刻み $d\varphi$ を使用する。
   - 衝突パラメータは既存 `Ray` 座標基底初期条件と整合する $b = \frac{r\sin\alpha}{\sqrt{1 - (r_g/r)\sin^2\alpha}}$ を使用する。
   - 外向きかつ $b \le b_c$ の光線は標準軌道を逆向きに参照する。
3. **Phase 3**: 背景切り替え（黒・市松/グリッド・星空）と出力ファイル名自動生成。RK4 側・軌道表側ともに 3D 脱出方向ベクトル基準で背景評価を統一する。
4. **Phase 4**: CTest 単体テストの追加と `rk4` vs `table` の精度・速度ベンチマーク検証。
