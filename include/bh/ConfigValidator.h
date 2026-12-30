#pragma once

#include <string>

#include "bh/Config.h"

namespace bh
{

/**
 * @brief SceneConfig を実行時検証し、不正があればエラーメッセージを返す（正常時は空文字列）。
 *
 * NaN / ±inf を含む全数値の不変条件をチェックする。
 */
std::string validateSceneConfig(const SceneConfig &cfg);

/**
 * @brief IntegratorConfig を実行時検証し、不正があればエラーメッセージを返す（正常時は空文字列）。
 */
std::string validateIntegratorConfig(const IntegratorConfig &cfg);

/**
 * @brief CameraConfig を実行時検証し、不正があればエラーメッセージを返す（正常時は空文字列）。
 */
std::string validateCameraConfig(const CameraConfig &cfg);

/**
 * @brief TableConfig を実行時検証し、不正があればエラーメッセージを返す（正常時は空文字列）。
 */
std::string validateTableConfig(const TableConfig &cfg);

/**
 * @brief GeodesicTable 構築に必要な SceneConfig と TableConfig のクロス整合性を検証する。
 *
 * 両構造体の個別検証に加え、実効上限 effectiveBMax > bMin を満たすかも確認する。
 *
 * @return 正常時は空文字列、不正時はエラー理由
 */
std::string validateGeodesicTableConfigs(const SceneConfig &scene, const TableConfig &table);

/**
 * @brief GeodesicTable 構築設定を検証し、不正な場合は std::invalid_argument を送出する。
 */
void validateGeodesicTableConfigsOrThrow(const SceneConfig &scene, const TableConfig &table);

} // namespace bh
