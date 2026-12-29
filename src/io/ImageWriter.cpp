#include "bh/io/ImageWriter.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <png.h>
#include <vector>

namespace bh
{

bool writePng(const std::string &filePath, int width, int height, const std::vector<Vec3> &pixels)
{
  if (width <= 0 || height <= 0)
  {
    std::cerr << "Error: Invalid image dimensions (" << width << "x" << height << ").\n";
    return false;
  }

  const size_t expectedSize = static_cast<size_t>(width) * static_cast<size_t>(height);
  if (pixels.size() != expectedSize)
  {
    std::cerr << "Error: Pixel buffer size mismatch.\n";
    return false;
  }

  // libpng の longjmp 時にデストラクタがスキップされる未定義動作を防ぐため、
  // 非トリビアルな rowBuffer は setjmp より前に構築しておく
  std::vector<png_byte> rowBuffer(static_cast<size_t>(width) * 3);

  FILE *fp = std::fopen(filePath.c_str(), "wb");
  if (!fp)
  {
    std::cerr << "Error: Failed to open output file: " << filePath << "\n";
    return false;
  }

  png_structp png = png_create_write_struct(PNG_LIBPNG_VER_STRING, nullptr, nullptr, nullptr);
  if (!png)
  {
    std::cerr << "Error: Failed to create png_struct.\n";
    std::fclose(fp);
    return false;
  }

  png_infop info = png_create_info_struct(png);
  if (!info)
  {
    std::cerr << "Error: Failed to create png_info.\n";
    png_destroy_write_struct(&png, nullptr);
    std::fclose(fp);
    return false;
  }

  // libpng の内部エラー時にここへジャンプしてリソースを解放する
  if (setjmp(png_jmpbuf(png)))
  {
    std::cerr << "Error: libpng failed while writing: " << filePath << "\n";
    png_destroy_write_struct(&png, &info);
    std::fclose(fp);
    return false;
  }

  png_init_io(png, fp);

  png_set_IHDR(
      png,
      info,
      static_cast<png_uint_32>(width),
      static_cast<png_uint_32>(height),
      8,
      PNG_COLOR_TYPE_RGB,
      PNG_INTERLACE_NONE,
      PNG_COMPRESSION_TYPE_DEFAULT,
      PNG_FILTER_TYPE_DEFAULT);
  png_write_info(png, info);

  for (int y = 0; y < height; ++y)
  {
    for (int x = 0; x < width; ++x)
    {
      const Vec3 &c = pixels[static_cast<size_t>(y) * static_cast<size_t>(width) + static_cast<size_t>(x)];
      const size_t idx = static_cast<size_t>(x) * 3;
      rowBuffer[idx + 0] = static_cast<png_byte>(std::lround(std::clamp(c.x(), 0.0, 255.0)));
      rowBuffer[idx + 1] = static_cast<png_byte>(std::lround(std::clamp(c.y(), 0.0, 255.0)));
      rowBuffer[idx + 2] = static_cast<png_byte>(std::lround(std::clamp(c.z(), 0.0, 255.0)));
    }
    png_write_row(png, rowBuffer.data());
  }

  png_write_end(png, nullptr);
  png_destroy_write_struct(&png, &info);
  std::fclose(fp);
  return true;
}

} // namespace bh
