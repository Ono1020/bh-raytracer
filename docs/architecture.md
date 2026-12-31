# bh-raytracer アーキテクチャと設計方針

この文書は、現在の `main` における構成と処理の流れを説明します。標準軌道表に至った経緯や試作時の検証結果は [最適化法の記録](optimization-notes.md) に分けてあります。

## 1. 全体の流れ

```text
main
  ├─ table / benchmark
  │    └─ SceneTracer
  │         └─ TrajectoryEvaluator
  │              ├─ GeodesicTable / StandardOrbit
  │              ├─ 弱場1次摂動解
  │              └─ RK4 フォールバック（Ray）
  │         └─ EvaluatedTrajectory
  │              └─ 降着円盤交差・結末判定
  └─ rk4 / benchmark
       └─ Ray（ピクセルごとに RK4 積分）

描画結果 -> ImageWriter -> PNG
```

各コンポーネントの責務は次のとおりです。

| コンポーネント | 責務 |
|---|---|
| `main` | CLI 解析、カメラ生成、OpenMP レンダリングループ、ベンチマーク集計 |
| `SceneTracer` | 1本の光線について、降着円盤との交差と最終結末を判定 |
| `TrajectoryEvaluator` | 光線の位置と方向から衝突パラメータ $`b`$、軌道面、内向き／外向きを求め、評価モデルを選択 |
| `EvaluatedTrajectory` | 軌道表・弱場近似・フォールバックを共通の進行角で評価するための軽量ハンドル |
| `GeodesicTable` | 衝突パラメータ $`b`$ ごとの標準軌道を保持し、隣接する2軌道を検索 |
| `StandardOrbit` | 1本の標準軌道について $`u=1/r`$ のサンプル列と終端情報を保持 |
| `Ray` | 球座標における RK4 測地線追跡。従来方式とフォールバックで使用 |
| `ImageWriter` | libpng による 8-bit RGB PNG 出力 |

## 2. ディレクトリ構成

```text
bh-raytracer/
├── CMakeLists.txt
├── README.md
├── docs/
│   ├── assets/example-4k.png
│   ├── CHANGELOG.md
│   ├── architecture.md
│   └── optimization-notes.md
├── include/bh/
│   ├── Config.h
│   ├── ConfigValidator.h
│   ├── Constants.h
│   ├── io/ImageWriter.h
│   ├── math/Vec3.h
│   ├── physics/
│   │   ├── Ray.h
│   │   ├── StandardOrbit.h
│   │   ├── GeodesicTable.h
│   │   ├── TrajectoryEvaluator.h
│   │   └── EvaluatedTrajectory.h
│   └── render/SceneTracer.h
└── src/
    ├── main.cpp
    ├── ConfigValidator.cpp
    ├── io/ImageWriter.cpp
    ├── math/Vec3.cpp
    ├── physics/
    │   ├── Ray.cpp
    │   ├── StandardOrbit.cpp
    │   ├── GeodesicTable.cpp
    │   ├── TrajectoryEvaluator.cpp
    │   └── EvaluatedTrajectory.cpp
    └── render/SceneTracer.cpp
```

## 3. CMake ターゲット構成

- **`bh_core`**（STATIC ライブラリ）
  - ソース: `src/ConfigValidator.cpp`, `src/math/Vec3.cpp`, `src/physics/Ray.cpp`, `src/physics/StandardOrbit.cpp`, `src/physics/GeodesicTable.cpp`, `src/physics/EvaluatedTrajectory.cpp`, `src/physics/TrajectoryEvaluator.cpp`, `src/render/SceneTracer.cpp`, `src/io/ImageWriter.cpp`
  - インクルードパス: `include/`（`PUBLIC`）
  - 依存ライブラリ: `PNG::PNG`, `OpenMP::OpenMP_CXX`（いずれも `PUBLIC`）
  - コンパイルオプション: `-Wall -Wextra`、Release 時は `-O3`
- **`bh_raytracer`**（実行ファイル）
  - ソース: `src/main.cpp`
  - リンク: `bh_core`
- **CTest**: `include(CTest)` により単体テスト追加の土台を用意済み。テスト本体の追加は Phase 4 で行う予定です。

## 4. 名前空間と設定

すべてのシンボルは `namespace bh` に置き、不変定数は `bh::constants` にまとめています。

`include/bh/Constants.h` には、円周率 `kPi` と臨界衝突パラメータ係数 `kCriticalImpactFactor`（$`b_c/r_g=3\sqrt{3}/2`$）を置いています。

`include/bh/Config.h` の設定構造体は次の4つです。

| 構造体 | 主な内容 |
|---|---|
| `SceneConfig` | シュヴァルツシルト半径、計算領域、降着円盤の内径・外径・半厚み |
| `IntegratorConfig` | RK4 のアフィンパラメータ刻み幅と最大ステップ数 |
| `CameraConfig` | カメラ位置、注視点、ロール角、焦点距離、画角、画像サイズ |
| `TableConfig` | 標準軌道表の $`b`$ 範囲、サンプル数、角度刻み、打ち切り上限 |

既定値では、シュヴァルツシルト半径 $`r_g=1`$、計算領域の上限半径 $`R_{\max}=30`$、降着円盤は $`3\le r\le8`$ です。標準軌道表は $`0.05\le b\le20`$ を対象とし、等間隔サンプルと臨界衝突パラメータ $`b_c`$ 近傍の対数間隔サンプルを組み合わせています。

設定値の妥当性は、`Config.h` のコンパイル時判定と `ConfigValidator` による実行時検証で確認します。

## 5. 物理モデル

### 単位系とカメラ

幾何学単位系（$`c=1, G=1`$）を使い、シュヴァルツシルト半径 $`r_g=2GM/c^2`$ を `rBH = 1.0` としています。

既存仕様との互換性のため、光線の始点は `camera.position` ではなく、ピンホール位置 `camera.position - camera.focalLength * cameraDir` としています。

### 衝突パラメータ

光線の始点を $`\mathbf{pos}`$、単位方向ベクトルを $`\mathbf{dir}`$、$`r=|\mathbf{pos}|`$ とします。動径方向と光線方向のなす角を $`\alpha`$ とすると、現在の `Ray` の座標基底初期条件と整合する衝突パラメータは

$$
b=\frac{r\sin\alpha}{\sqrt{1-\dfrac{r_g}{r}\sin^2\alpha}}
$$

です。$`\cos\alpha`$ の符号により、光線が内向きか外向きかを判定します。

### 標準軌道表

標準軌道は、上限半径 $`R_{\max}`$ から内向きに入射する軌道として事前計算します。軌道表の位相はこの開始点をゼロとし、各標準軌道は $`u=1/r`$ のサンプル列、結末、終端位相、終端での傾きなどを保持します。

描画時には、カメラ半径に対応する標準軌道上の開始位相を探します。カメラ位置をゼロとする進行角を $`\psi`$、標準軌道表の位相を $`\varphi`$、開始位相を $`\varphi_{\mathrm{start}}`$ とすると、内向き光線では

$$
\varphi=\varphi_{\mathrm{start}}+\psi
$$

を読みます。外向き光線では時間反転対称性により、標準軌道を逆向きに読んで

$$
\varphi=\varphi_{\mathrm{start}}-\psi
$$

とします。

隣接する2本の標準軌道を補間するときは、同じ $`\varphi`$ ではなく、カメラ位置から測った同じ $`\psi`$ で評価した $`u`$ を補間します。臨界衝突パラメータ $`b_c`$ を跨いで結末が食い違う場合は、補間せず近い側の1軌道を採用します。

### 弱場近似とフォールバック

$`b`$ が標準軌道表の上限を超える場合は、弱場1次摂動解を使います。最接近点をゼロとする角度を $`\theta`$ とすると、軌道は

$$
u(\theta)=\frac{\cos\theta}{b}+\frac{r_g}{2b^2}\left(1+\sin^2\theta\right)
$$

と表されます。$`\theta<0`$ が最接近点へ近づく側、$`\theta>0`$ が遠ざかる側です。

次のような場合は、軌道表や弱場近似で評価せず、RK4 積分へフォールバックします。

- カメラが光子球の内側、または計算領域の上限半径以上にある
- 光線がほぼ動径方向で、軌道面を安定して定められない
- $`b`$ が標準軌道表の下限未満である
- カメラ半径に対応する開始位相を標準軌道上で見つけられない

### 降着円盤と結末

軌道表方式と弱場近似では、降着円盤を赤道面 $`z=0`$ 上の円環 $`3\le r\le8`$ として扱います。光線が赤道面を横切る進行角を求め、その位置の半径が円環の範囲内にあるかで判定します。

一方、RK4 方式では、半径が $`3\le r\le8`$ で、かつ $`|z|<0.05`$ の範囲を降着円盤として判定します。そのため、両方式の画像差分には、軌道計算の誤差だけでなく円盤モデルの違いも含まれます。

光線の結末は次の3種類です。

| 結末 | 意味 |
|---|---|
| `Captured` | ブラックホールへ捕獲された |
| `Escaped` | 計算領域の外へ脱出した |
| `Truncated` | 角度上限などにより計算を打ち切った |

## 6. RK4 実装の仕様

`Ray::update()` では既存ベースラインとの数値一致を保つため、$`f=1-r_g/r`$ および $`dt/d\lambda=E/f`$ をステップ開始時の $`r`$ で固定して RK4 の $`k_1`$〜$`k_4`$ を評価しています。

RK4 方式は、従来方式として画像を生成するだけでなく、軌道表方式のフォールバックとベンチマーク比較にも使われます。

## 7. 開発ロードマップ

1. **Phase 1（完了）**: CMake 化、`include/bh/`・`src/` 分離、libpng PNG 出力、コメント充実化、`namespace bh` と設定構造体の整理。
2. **Phase 2（完了）**: 標準軌道表、弱場近似、`TrajectoryEvaluator` / `EvaluatedTrajectory` / `SceneTracer` による層分離、CLI の `--mode table|rk4|benchmark` 統合。
3. **Phase 3**: 背景切り替え（黒・市松/グリッド・星空）と出力ファイル名自動生成。RK4 側・軌道表側ともに 3D 脱出方向ベクトル基準で背景評価を統一する。
4. **Phase 4**: CTest 単体テストの追加と `rk4` vs `table` の精度・速度ベンチマーク検証。
