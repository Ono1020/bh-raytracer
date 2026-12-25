#pragma once

#include <string>
#include <vector>

#include "bh/math/Vec3.h"

namespace bh
{

/**
 * @brief ピクセル配列を 8-bit RGB の PNG 画像としてファイルへ書き出す。
 *
 * @param filePath 出力先 PNG ファイルパス
 * @param width 画像の幅（ピクセル数、1以上）
 * @param height 画像の高さ（ピクセル数、1以上）
 * @param pixels 行優先（width * height）の RGB 配列（各チャンネル 0.0〜255.0）
 * @return 成功時 true、失敗時 false
 */
bool writePng(const std::string &filePath, int width, int height, const std::vector<Vec3> &pixels);

} // namespace bh
