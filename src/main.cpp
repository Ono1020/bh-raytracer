#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "bh/Config.h"
#include "bh/ConfigValidator.h"
#include "bh/Constants.h"
#include "bh/io/ImageWriter.h"
#include "bh/math/Vec3.h"
#include "bh/physics/EvaluatedTrajectory.h"
#include "bh/physics/GeodesicTable.h"
#include "bh/physics/Ray.h"
#include "bh/physics/StandardOrbit.h"
#include "bh/physics/TrajectoryEvaluator.h"
#include "bh/render/SceneTracer.h"

namespace
{

/// レンダリング実行モード
enum class RenderMode
{
  /// 標準軌道表 + 弱場近似 + 必要時RK4フォールバック（高速）
  Table,
  /// 従来の全ピクセル RK4 測地線積分（ベースライン）
  Rk4,
  /// Rk4 と Table を連続実行して速度倍率と画像差分統計を比較
  Benchmark
};

/// コマンドライン引数の解析結果
struct CliOptions
{
  /// 実行モード（既定は Table）
  RenderMode mode = RenderMode::Table;
  /// 出力先 PNG ファイルパス
  std::string outputPath = "output.png";
  /// カメラ位置・注視点・画角・解像度設定
  bh::CameraConfig camera;
  /// --help / -h 指定時に true
  bool showHelp = false;
};

/// Table モード描画時のモデル別ピクセル内訳統計
struct TableRenderStats
{
  /// 標準軌道表で評価されたピクセル数
  long long tablePixels = 0;
  /// 弱場1次摂動解（b > b_max）で評価されたピクセル数
  long long weakFieldPixels = 0;
  /// 従来 RK4 積分へフォールバックしたピクセル数
  long long fallbackPixels = 0;
  /// 最大掃引角到達により打ち切られたピクセル数
  long long truncatedPixels = 0;
};

/// ピンホールカメラのスクリーン投影基底
struct CameraBasis
{
  /// 光線の開始座標（ピンホール位置）
  bh::Vec3 pinholePos;
  /// スクリーン左下隅の基準3D座標
  bh::Vec3 basePoint;
  /// 水平方向1ピクセルあたりの移動ベクトル
  bh::Vec3 unitH;
  /// 垂直方向1ピクセルあたりの移動ベクトル
  bh::Vec3 unitV;
};

/**
 * @brief CameraConfig からピンホール始点とスクリーン走査ベクトルを構築する。
 *
 * @param camera カメラ位置・注視点・焦点距離・画角・解像度設定
 * @return ピンホール始点とスクリーン走査基底
 */
CameraBasis buildCameraBasis(const bh::CameraConfig &camera)
{
  const bh::Vec3 cameraDir = bh::unitVector(camera.lookAt - camera.position);
  const double pov = camera.fovDeg * bh::constants::kPi / 180.0;
  const double aspectRatio = static_cast<double>(camera.imageHeight) / static_cast<double>(camera.imageWidth);

  const double cameraW = camera.focalLength * std::tan(pov / 2.0) * 2.0;
  const double cameraH = cameraW * aspectRatio;

  // 真上見下ろし／真下見上げ等で視線が Z 軸と平行になる場合の退化姿勢を防ぐため、
  // |cameraDir.z| >= 0.999 のときは基準の上方向を +Y へ自動切替する
  const bh::Vec3 refUp =
      (std::abs(cameraDir.z()) < 0.999) ? bh::Vec3(0.0, 0.0, 1.0) : bh::Vec3(0.0, 1.0, 0.0);
  const bh::Vec3 h0 = bh::unitVector(bh::cross(cameraDir, refUp));
  const bh::Vec3 v0 = bh::unitVector(bh::cross(cameraDir, h0));

  // ロール角 rollDeg に応じて視線軸まわりに (h0, v0) を回転させる
  const double rollRad = camera.rollDeg * bh::constants::kPi / 180.0;
  const double cosR = std::cos(rollRad);
  const double sinR = std::sin(rollRad);
  const bh::Vec3 h = cosR * h0 + sinR * v0;
  const bh::Vec3 v = -sinR * h0 + cosR * v0;

  CameraBasis basis;
  // 注意: 既存仕様互換のため、光線の始点はピンホール位置 (position - focalLength * cameraDir) とする
  basis.pinholePos = camera.position - camera.focalLength * cameraDir;
  basis.basePoint = camera.position - (cameraW * h) - (cameraH * v);
  basis.unitH = cameraW * h / static_cast<double>(camera.imageWidth) * 2.0;
  basis.unitV = cameraH * v / static_cast<double>(camera.imageHeight) * 2.0;
  return basis;
}

/// CLI の使い方・オプション一覧を標準出力へ表示する
void printUsage(const char *progName)
{
  std::cout
      << "Usage: " << progName << " [options] [output.png]\n"
      << "Options:\n"
      << "  --mode <table|rk4|benchmark>  Rendering mode (default: table)\n"
      << "  --width <W>                   Image width in pixels (default: 1000)\n"
      << "  --height <H>                  Image height in pixels (default: 1000)\n"
      << "  --camera <X> <Y> <Z>          Camera position (default: 0 -10 1)\n"
      << "  --lookat <X> <Y> <Z>          Camera look-at target (default: 0 0 0)\n"
      << "  --roll <DEG>                  Camera roll angle in degrees (default: 0)\n"
      << "  --output <PATH>               Output PNG path (default: output.png)\n"
      << "  --help                        Show this help message\n";
}

/// 文字列を有限の double 値へ安全に変換する（不正形式・NaN・±inf なら false）
bool parseDouble(const char *str, double &out)
{
  char *end = nullptr;
  out = std::strtod(str, &end);
  return (end != str && *end == '\0' && std::isfinite(out));
}

/// 文字列を正の整数値へ安全に変換する（0以下・不正形式なら false）
bool parseInt(const char *str, int &out)
{
  char *end = nullptr;
  const long val = std::strtol(str, &end, 10);
  if (end == str || *end != '\0' || val <= 0)
  {
    return false;
  }
  out = static_cast<int>(val);
  return true;
}

/// コマンドライン引数を解析して CliOptions へ格納する（不正引数なら false）
bool parseCli(int argc, char *argv[], CliOptions &opts)
{
  for (int i = 1; i < argc; ++i)
  {
    const std::string arg = argv[i];
    if (arg == "--help" || arg == "-h")
    {
      opts.showHelp = true;
      return true;
    }
    if (arg == "--mode")
    {
      if (i + 1 >= argc)
      {
        std::cerr << "Error: --mode requires an argument.\n";
        return false;
      }
      const std::string modeStr = argv[++i];
      if (modeStr == "table")
      {
        opts.mode = RenderMode::Table;
      }
      else if (modeStr == "rk4")
      {
        opts.mode = RenderMode::Rk4;
      }
      else if (modeStr == "benchmark")
      {
        opts.mode = RenderMode::Benchmark;
      }
      else
      {
        std::cerr << "Error: Unknown mode '" << modeStr << "'. Use table, rk4, or benchmark.\n";
        return false;
      }
    }
    else if (arg == "--width")
    {
      if (i + 1 >= argc || !parseInt(argv[++i], opts.camera.imageWidth))
      {
        std::cerr << "Error: --width requires a positive integer.\n";
        return false;
      }
    }
    else if (arg == "--height")
    {
      if (i + 1 >= argc || !parseInt(argv[++i], opts.camera.imageHeight))
      {
        std::cerr << "Error: --height requires a positive integer.\n";
        return false;
      }
    }
    else if (arg == "--camera")
    {
      double x = 0.0, y = 0.0, z = 0.0;
      if (i + 3 >= argc ||
          !parseDouble(argv[i + 1], x) ||
          !parseDouble(argv[i + 2], y) ||
          !parseDouble(argv[i + 3], z))
      {
        std::cerr << "Error: --camera requires 3 numeric arguments (X Y Z).\n";
        return false;
      }
      opts.camera.position = bh::Vec3(x, y, z);
      i += 3;
    }
    else if (arg == "--lookat")
    {
      double x = 0.0, y = 0.0, z = 0.0;
      if (i + 3 >= argc ||
          !parseDouble(argv[i + 1], x) ||
          !parseDouble(argv[i + 2], y) ||
          !parseDouble(argv[i + 3], z))
      {
        std::cerr << "Error: --lookat requires 3 numeric arguments (X Y Z).\n";
        return false;
      }
      opts.camera.lookAt = bh::Vec3(x, y, z);
      i += 3;
    }
    else if (arg == "--roll")
    {
      if (i + 1 >= argc || !parseDouble(argv[++i], opts.camera.rollDeg))
      {
        std::cerr << "Error: --roll requires a finite numeric angle in degrees.\n";
        return false;
      }
    }
    else if (arg == "--output")
    {
      if (i + 1 >= argc)
      {
        std::cerr << "Error: --output requires a file path.\n";
        return false;
      }
      opts.outputPath = argv[++i];
    }
    else if (!arg.empty() && arg[0] != '-')
    {
      opts.outputPath = arg;
    }
    else
    {
      std::cerr << "Error: Unknown option '" << arg << "'.\n";
      return false;
    }
  }
  return true;
}

/// 従来の RK4 測地線積分で全ピクセルを描画し、所要時間（ms）を計測する
std::vector<bh::Vec3> renderWithRk4(
    const bh::CameraConfig &camera,
    const bh::SceneConfig &scene,
    const bh::IntegratorConfig &integrator,
    double &elapsedMs)
{
  const int w = camera.imageWidth;
  const int h = camera.imageHeight;
  std::vector<bh::Vec3> colors(static_cast<size_t>(w) * static_cast<size_t>(h));
  const CameraBasis basis = buildCameraBasis(camera);

  const auto startTime = std::chrono::steady_clock::now();

#pragma omp parallel for schedule(dynamic, 4)
  for (int i = 0; i < h; ++i)
  {
    for (int j = 0; j < w; ++j)
    {
      const bh::Vec3 screenPos =
          basis.basePoint + static_cast<double>(j) * basis.unitH + static_cast<double>(i) * basis.unitV;
      const bh::Vec3 dir = bh::unitVector(screenPos - basis.pinholePos);

      bh::Ray ray(basis.pinholePos, dir, scene, integrator);
      ray.mainLoop();

      colors[static_cast<size_t>(i) * static_cast<size_t>(w) + static_cast<size_t>(j)] = ray.color();
    }
  }

  const auto endTime = std::chrono::steady_clock::now();
  elapsedMs = std::chrono::duration<double, std::milli>(endTime - startTime).count();
  return colors;
}

/// 標準軌道表トレーサー（SceneTracer）で全ピクセルを描画し、モデル別件数と所要時間（ms）を計測する
std::vector<bh::Vec3> renderWithTable(
    const bh::CameraConfig &camera,
    const bh::SceneTracer &tracer,
    TableRenderStats &stats,
    double &elapsedMs)
{
  const int w = camera.imageWidth;
  const int h = camera.imageHeight;
  std::vector<bh::Vec3> colors(static_cast<size_t>(w) * static_cast<size_t>(h));
  const CameraBasis basis = buildCameraBasis(camera);

  long long tablePixels = 0;
  long long weakFieldPixels = 0;
  long long fallbackPixels = 0;
  long long truncatedPixels = 0;

  const auto startTime = std::chrono::steady_clock::now();

  // スレッド間の競合を防ぐため、モデル別ピクセル件数は OpenMP reduction で集計する
#pragma omp parallel for schedule(dynamic, 4) reduction(+ : tablePixels, weakFieldPixels, fallbackPixels, truncatedPixels)
  for (int i = 0; i < h; ++i)
  {
    for (int j = 0; j < w; ++j)
    {
      const bh::Vec3 screenPos =
          basis.basePoint + static_cast<double>(j) * basis.unitH + static_cast<double>(i) * basis.unitV;
      const bh::Vec3 dir = bh::unitVector(screenPos - basis.pinholePos);

      const bh::TraceResult res = tracer.trace(basis.pinholePos, dir);
      colors[static_cast<size_t>(i) * static_cast<size_t>(w) + static_cast<size_t>(j)] = res.color;

      if (res.model == bh::TrajectoryModel::Table)
      {
        ++tablePixels;
      }
      else if (res.model == bh::TrajectoryModel::WeakField)
      {
        ++weakFieldPixels;
      }
      else
      {
        ++fallbackPixels;
      }

      if (res.outcome == bh::RayOutcome::Truncated)
      {
        ++truncatedPixels;
      }
    }
  }

  const auto endTime = std::chrono::steady_clock::now();
  elapsedMs = std::chrono::duration<double, std::milli>(endTime - startTime).count();

  stats.tablePixels = tablePixels;
  stats.weakFieldPixels = weakFieldPixels;
  stats.fallbackPixels = fallbackPixels;
  stats.truncatedPixels = truncatedPixels;
  return colors;
}

/// ベンチマーク用にファイル名末尾（拡張子直前）へ "_rk4" 等のサフィックスを付与する
std::string appendPathSuffix(const std::string &path, const std::string &suffix)
{
  const size_t dotPos = path.rfind('.');
  const size_t slashPos = path.find_last_of("/\\");
  if (dotPos != std::string::npos && (slashPos == std::string::npos || dotPos > slashPos))
  {
    return path.substr(0, dotPos) + suffix + path.substr(dotPos);
  }
  return path + suffix + ".png";
}

/// 基準画像（RK4）とテスト画像（Table）の 8-bit 量子化後のピクセル差分統計を出力する
void printImageComparison(const std::vector<bh::Vec3> &refImg, const std::vector<bh::Vec3> &testImg)
{
  const size_t totalPixels = refImg.size();
  size_t exactMatches = 0;
  size_t diffOver16 = 0;
  long long sumAbsDiff = 0;
  int maxChannelDiff = 0;

  for (size_t i = 0; i < totalPixels; ++i)
  {
    const int r1 = static_cast<int>(std::lround(std::clamp(refImg[i].x(), 0.0, 255.0)));
    const int g1 = static_cast<int>(std::lround(std::clamp(refImg[i].y(), 0.0, 255.0)));
    const int b1 = static_cast<int>(std::lround(std::clamp(refImg[i].z(), 0.0, 255.0)));

    const int r2 = static_cast<int>(std::lround(std::clamp(testImg[i].x(), 0.0, 255.0)));
    const int g2 = static_cast<int>(std::lround(std::clamp(testImg[i].y(), 0.0, 255.0)));
    const int b2 = static_cast<int>(std::lround(std::clamp(testImg[i].z(), 0.0, 255.0)));

    const int dr = std::abs(r1 - r2);
    const int dg = std::abs(g1 - g2);
    const int db = std::abs(b1 - b2);
    const int pixMax = std::max({dr, dg, db});

    if (pixMax == 0)
    {
      ++exactMatches;
    }
    if (pixMax > 16)
    {
      ++diffOver16;
    }
    sumAbsDiff += dr + dg + db;
    maxChannelDiff = std::max(maxChannelDiff, pixMax);
  }

  const double exactPct = 100.0 * static_cast<double>(exactMatches) / static_cast<double>(totalPixels);
  const double meanAbsDiff = static_cast<double>(sumAbsDiff) / static_cast<double>(totalPixels * 3);

  std::cerr << std::fixed << std::setprecision(4)
            << "=== Image Diff (RK4 vs Table) ===\n"
            << "Exact match pixels : " << exactMatches << " / " << totalPixels
            << " (" << exactPct << "%)\n"
            << "Mean abs diff      : " << meanAbsDiff << " / 255\n"
            << "Diff > 16 pixels   : " << diffOver16 << "\n"
            << "Max channel diff   : " << maxChannelDiff << "\n";
}

} // namespace

int main(int argc, char *argv[])
{
  CliOptions opts;
  if (!parseCli(argc, argv, opts))
  {
    printUsage(argv[0]);
    return 1;
  }
  if (opts.showHelp)
  {
    printUsage(argv[0]);
    return 0;
  }

  const bh::SceneConfig scene;
  const bh::IntegratorConfig integrator;
  const bh::TableConfig tableConfig;

  // 実行時入力を含むすべての設定を入り口で1回検証し、不正設定のまま描画へ進まないようにする
  if (const std::string err = bh::validateCameraConfig(opts.camera); !err.empty())
  {
    std::cerr << "Configuration Error: " << err << "\n";
    return 1;
  }
  if (const std::string err = bh::validateIntegratorConfig(integrator); !err.empty())
  {
    std::cerr << "Configuration Error: " << err << "\n";
    return 1;
  }
  const std::string tableErr = (opts.mode == RenderMode::Rk4)
                                   ? bh::validateSceneConfig(scene)
                                   : bh::validateGeodesicTableConfigs(scene, tableConfig);
  if (!tableErr.empty())
  {
    std::cerr << "Configuration Error: " << tableErr << "\n";
    return 1;
  }

  if (opts.mode == RenderMode::Rk4)
  {
    double rk4Ms = 0.0;
    const std::vector<bh::Vec3> colors = renderWithRk4(opts.camera, scene, integrator, rk4Ms);
    std::cerr << std::fixed << std::setprecision(3)
              << "Mode: rk4 | Resolution: " << opts.camera.imageWidth << "x" << opts.camera.imageHeight
              << " | Render time: " << rk4Ms << " ms\n";
    if (!bh::writePng(opts.outputPath, opts.camera.imageWidth, opts.camera.imageHeight, colors))
    {
      return 1;
    }
    return 0;
  }

  // Table または Benchmark モード: 標準軌道表を生成
  const auto tableStart = std::chrono::steady_clock::now();
  const bh::GeodesicTable table(scene, tableConfig);
  const auto tableEnd = std::chrono::steady_clock::now();
  const double tableBuildMs = std::chrono::duration<double, std::milli>(tableEnd - tableStart).count();

  const bh::SceneTracer tracer(table, integrator);

  if (opts.mode == RenderMode::Table)
  {
    TableRenderStats stats;
    double renderMs = 0.0;
    const std::vector<bh::Vec3> colors = renderWithTable(opts.camera, tracer, stats, renderMs);

    std::cerr << std::fixed << std::setprecision(3)
              << "Mode: table | Resolution: " << opts.camera.imageWidth << "x" << opts.camera.imageHeight
              << " | Orbits: " << table.size() << "\n"
              << "Table build time : " << tableBuildMs << " ms\n"
              << "Render time      : " << renderMs << " ms\n"
              << "Pixels (Table / WeakField / Fallback / Truncated): "
              << stats.tablePixels << " / " << stats.weakFieldPixels << " / "
              << stats.fallbackPixels << " / " << stats.truncatedPixels << "\n";

    if (!bh::writePng(opts.outputPath, opts.camera.imageWidth, opts.camera.imageHeight, colors))
    {
      return 1;
    }
    return 0;
  }

  // Benchmark モード
  double rk4Ms = 0.0;
  const std::vector<bh::Vec3> rk4Img = renderWithRk4(opts.camera, scene, integrator, rk4Ms);

  TableRenderStats stats;
  double tableRenderMs = 0.0;
  const std::vector<bh::Vec3> tableImg = renderWithTable(opts.camera, tracer, stats, tableRenderMs);

  const double totalTableMs = tableBuildMs + tableRenderMs;
  const double speedupRenderOnly = (tableRenderMs > 0.0) ? (rk4Ms / tableRenderMs) : 0.0;
  const double speedupWithBuild = (totalTableMs > 0.0) ? (rk4Ms / totalTableMs) : 0.0;

  std::cerr << std::fixed << std::setprecision(3)
            << "=== Benchmark (" << opts.camera.imageWidth << "x" << opts.camera.imageHeight
            << ", Orbits: " << table.size() << ") ===\n"
            << "RK4 render time    : " << rk4Ms << " ms\n"
            << "Table build time   : " << tableBuildMs << " ms\n"
            << "Table render time  : " << tableRenderMs << " ms\n"
            << "Table total time   : " << totalTableMs << " ms\n"
            << std::setprecision(1)
            << "Speedup (render)   : " << speedupRenderOnly << "x\n"
            << "Speedup (total)    : " << speedupWithBuild << "x\n"
            << "Table pixels       : " << stats.tablePixels << "\n"
            << "WeakField pixels   : " << stats.weakFieldPixels << "\n"
            << "Fallback pixels    : " << stats.fallbackPixels << "\n"
            << "Truncated pixels   : " << stats.truncatedPixels << "\n";

  printImageComparison(rk4Img, tableImg);

  const std::string rk4Out = appendPathSuffix(opts.outputPath, "_rk4");
  const std::string tableOut = appendPathSuffix(opts.outputPath, "_table");
  if (!bh::writePng(rk4Out, opts.camera.imageWidth, opts.camera.imageHeight, rk4Img) ||
      !bh::writePng(tableOut, opts.camera.imageWidth, opts.camera.imageHeight, tableImg))
  {
    return 1;
  }
  return 0;
}
