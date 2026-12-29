# Changelog

## [Unreleased] - Phase 1 (CMake移行・構成整理・PNG出力対応)

### Added
- `CMakeLists.txt` を新設（C++17, OpenMP, libpng, CTest 土台、Release `-O3`、`-Wall -Wextra`）。
- `bh::writePng`（`include/bh/io/ImageWriter.h`, `src/io/ImageWriter.cpp`）を追加し、8-bit RGB PNG 出力に対応。
- `include/bh/Constants.h`（`bh::constants::kPi`）および `include/bh/Config.h`（`SceneConfig`, `IntegratorConfig`, `CameraConfig`）を追加。
- `docs/optimization-notes.md`, `docs/architecture.md`, `docs/CHANGELOG.md` を追加。

### Changed
- ディレクトリ構成を `include/bh/`（公開ヘッダ）と `src/`（実装）に整理。
- `Vec3`, `Ray`, `writePng` をすべて `namespace bh` に統一。
- `Ray` のコンストラクタを `const Vec3&` 参照渡しおよび設定構造体受け渡しに変更し、未使用メンバ変数・デッドコード・未使用引数を整理。
- `Ray::mainLoop()` に `maxRk4Steps`（既定 200,000）による無限ループ防止ガードを追加。
- 物理・数学モデル（シュヴァルツシルト計量、保存エネルギー $E$、測地線方程式、RK4、カメラ投影）に関する日本語コメントを充実化。
- `src/main.cpp` の OpenMP ループ内変数スコープ・進捗カウント原子操作を整理し、波括弧スタイルを Allman 風に統一。
