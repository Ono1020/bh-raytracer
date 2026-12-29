#include <omp.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "bh/Config.h"
#include "bh/Constants.h"
#include "bh/io/ImageWriter.h"
#include "bh/math/Vec3.h"
#include "bh/physics/Ray.h"

int main(int argc, char *argv[])
{
  const bh::SceneConfig scene;
  const bh::IntegratorConfig integrator;
  const bh::CameraConfig camera;

  const int imageWidth = camera.imageWidth;
  const int imageHeight = camera.imageHeight;
  const std::string outputPath = (argc >= 2) ? argv[1] : "output.png";

  std::vector<bh::Vec3> colors(static_cast<size_t>(imageHeight) * static_cast<size_t>(imageWidth));

  // カメラ設定: 既定では視点 (0, -10, 1) から原点（ブラックホール中心）を注視するピンホールカメラ
  const bh::Vec3 cameraDir = bh::unitVector(camera.lookAt - camera.position);
  const double pov = camera.fovDeg * bh::constants::kPi / 180.0;
  const double aspectRatio = static_cast<double>(imageHeight) / static_cast<double>(imageWidth);

  const double cameraW = camera.focalLength * std::tan(pov / 2.0) * 2.0;
  const double cameraH = cameraW * aspectRatio;
  const bh::Vec3 h = bh::unitVector(bh::cross(cameraDir, camera.vup)); // スクリーン水平基底
  const bh::Vec3 v = bh::unitVector(bh::cross(cameraDir, h));          // スクリーン垂直基底

  // スクリーン左下（基準点）と1ピクセルあたりの移動ベクトル
  // 注意: 既存仕様互換のため、光線の始点はピンホール位置 (position - focalLength * cameraDir) とする
  const bh::Vec3 pinholePos = camera.position - camera.focalLength * cameraDir;
  const bh::Vec3 basePoint = camera.position - (cameraW * h) - (cameraH * v);
  const bh::Vec3 unitH = cameraW * h / static_cast<double>(imageWidth) * 2.0;
  const bh::Vec3 unitV = cameraH * v / static_cast<double>(imageHeight) * 2.0;

  int completedPixels = 0;
  const int totalPixels = imageWidth * imageHeight;

#pragma omp parallel for schedule(dynamic, 4)
  for (int i = 0; i < imageHeight; ++i)
  {
    for (int j = 0; j < imageWidth; ++j)
    {
      const bh::Vec3 screenPos = basePoint + static_cast<double>(j) * unitH + static_cast<double>(i) * unitV;
      const bh::Vec3 dir = bh::unitVector(screenPos - pinholePos);

      bh::Ray ray(pinholePos, dir, scene, integrator);
      ray.mainLoop();

      colors[static_cast<size_t>(i) * static_cast<size_t>(imageWidth) + static_cast<size_t>(j)] = ray.color();
    }

#pragma omp atomic
    completedPixels += imageWidth;

    if (omp_get_thread_num() == 0)
    {
      int currentCompleted = 0;
#pragma omp atomic read
      currentCompleted = completedPixels;
#pragma omp critical(progress_output)
      {
        const double progress = static_cast<double>(currentCompleted) / static_cast<double>(totalPixels) * 100.0;
        std::cerr << "\rProgress: " << progress << "% " << std::flush;
      }
    }
  }

  std::cerr << "\nWriting PNG to " << outputPath << "...\n";
  if (!bh::writePng(outputPath, imageWidth, imageHeight, colors))
  {
    return 1;
  }

  std::cerr << "Done.\n";
  return 0;
}
