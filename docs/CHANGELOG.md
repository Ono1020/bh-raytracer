# Changelog

## [Unreleased]

### Phase 2（標準軌道表・弱場近似・benchmark モード）

#### Added

- 標準軌道表 `GeodesicTable` と標準軌道データ `StandardOrbit` を追加し、衝突パラメータ $`b`$ で軌道を参照できるようにした。
- 光線ごとの軌跡評価を行う `TrajectoryEvaluator` と、評価済み軌跡を共通の進行角で扱う `EvaluatedTrajectory` を追加した。
- 降着円盤交差と光線の結末を判定する `SceneTracer` を追加した。
- $`b`$ が標準軌道表の上限を超える光線に対する弱場1次摂動解を追加した。
- CLI に `--mode table|rk4|benchmark`、`--width`、`--height`、`--camera`、`--lookat`、`--roll`、`--output` を追加した。
- 設定値のコンパイル時判定と実行時検証を行う `ConfigValidator` を追加した。
- README に 3840×2160 の実行例とベンチマーク結果を追加した。

#### Changed

- 既定の描画方式を、ピクセルごとの RK4 積分から標準軌道表方式へ変更した。従来方式は `--mode rk4` で利用できる。
- カメラの上方向指定を `vup` からロール角 `rollDeg` へ変更した。
- 軌道表・軌跡評価で使う角度と微分の名前を、基準点や役割が分かる名前へ統一した。
- README、`docs/architecture.md`、`docs/optimization-notes.md` を Phase 2 実装後の内容へ更新した。

### Phase 1（CMake 移行・構成整理・PNG 出力対応）

#### Added

- `CMakeLists.txt` を新設（C++17、OpenMP、libpng、CTest 土台、Release `-O3`、`-Wall -Wextra`）。
- `bh::writePng`（`include/bh/io/ImageWriter.h`, `src/io/ImageWriter.cpp`）を追加し、8-bit RGB PNG 出力に対応した。
- `include/bh/Constants.h` および `include/bh/Config.h` を追加した。
- `docs/optimization-notes.md`、`docs/architecture.md`、`docs/CHANGELOG.md` を追加した。

#### Changed

- ディレクトリ構成を `include/bh/`（公開ヘッダ）と `src/`（実装）に整理した。
- `Vec3`、`Ray`、`writePng` をすべて `namespace bh` に統一した。
- `Ray` のコンストラクタを `const Vec3&` 参照渡しおよび設定構造体受け渡しに変更し、未使用メンバ変数・デッドコード・未使用引数を整理した。
- `Ray::mainLoop()` に `maxRk4Steps`（既定 200,000）による無限ループ防止ガードを追加した。
- 物理・数学モデルに関する日本語コメントを充実化した。
- `src/main.cpp` の OpenMP ループ内変数スコープ・進捗カウント原子操作を整理し、波括弧スタイルを Allman 風に統一した。
