#include "bh/ConfigValidator.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace bh
{

namespace
{

inline bool isFiniteVec3(const Vec3 &v)
{
  return std::isfinite(v.x()) && std::isfinite(v.y()) && std::isfinite(v.z());
}

} // namespace

std::string validateSceneConfig(const SceneConfig &cfg)
{
  if (!std::isfinite(cfg.rBH) || cfg.rBH <= 0.0)
  {
    return "SceneConfig::rBH must be finite and > 0.";
  }
  if (!std::isfinite(cfg.worldSize) || cfg.worldSize <= 1.5 * cfg.rBH)
  {
    return "SceneConfig::worldSize must be finite and > 1.5 * rBH (photon sphere).";
  }
  if (!std::isfinite(cfg.rAccretionIn) || cfg.rAccretionIn <= cfg.rBH)
  {
    return "SceneConfig::rAccretionIn must be finite and > rBH.";
  }
  if (!std::isfinite(cfg.rAccretionOut) || cfg.rAccretionOut < cfg.rAccretionIn)
  {
    return "SceneConfig::rAccretionOut must be finite and >= rAccretionIn.";
  }
  if (cfg.rAccretionOut >= cfg.worldSize)
  {
    return "SceneConfig::rAccretionOut must be < worldSize.";
  }
  if (!std::isfinite(cfg.thicknessTheta) || cfg.thicknessTheta <= 0.0)
  {
    return "SceneConfig::thicknessTheta must be finite and > 0.";
  }
  return "";
}

std::string validateIntegratorConfig(const IntegratorConfig &cfg)
{
  if (!std::isfinite(cfg.dLambda) || cfg.dLambda <= 0.0)
  {
    return "IntegratorConfig::dLambda must be finite and > 0.";
  }
  if (cfg.maxRk4Steps <= 0)
  {
    return "IntegratorConfig::maxRk4Steps must be > 0.";
  }
  return "";
}

std::string validateCameraConfig(const CameraConfig &cfg)
{
  if (!isFiniteVec3(cfg.position))
  {
    return "CameraConfig::position must contain finite coordinates.";
  }
  if (!isFiniteVec3(cfg.lookAt))
  {
    return "CameraConfig::lookAt must contain finite coordinates.";
  }
  if ((cfg.lookAt - cfg.position).length_squared() <= 0.0)
  {
    return "CameraConfig::lookAt must differ from position.";
  }
  if (!std::isfinite(cfg.rollDeg))
  {
    return "CameraConfig::rollDeg must be finite.";
  }
  if (!std::isfinite(cfg.focalLength) || cfg.focalLength <= 0.0)
  {
    return "CameraConfig::focalLength must be finite and > 0.";
  }
  if (!std::isfinite(cfg.fovDeg) || cfg.fovDeg <= 0.0 || cfg.fovDeg >= 180.0)
  {
    return "CameraConfig::fovDeg must be finite and in (0, 180).";
  }
  if (cfg.imageWidth <= 0 || cfg.imageHeight <= 0)
  {
    return "CameraConfig::imageWidth and imageHeight must be > 0.";
  }
  return "";
}

std::string validateTableConfig(const TableConfig &cfg)
{
  if (!std::isfinite(cfg.bMin) || cfg.bMin <= 0.0)
  {
    return "TableConfig::bMin must be finite and > 0.";
  }
  if (!std::isfinite(cfg.bMax) || cfg.bMax <= cfg.bMin)
  {
    return "TableConfig::bMax must be finite and > bMin.";
  }
  if (cfg.uniformSamples < 2)
  {
    return "TableConfig::uniformSamples must be >= 2.";
  }
  if (cfg.criticalSamplesPerSide < 0)
  {
    return "TableConfig::criticalSamplesPerSide must be >= 0.";
  }
  if (cfg.criticalSamplesPerSide > 0)
  {
    if (!std::isfinite(cfg.criticalMinDelta) || cfg.criticalMinDelta <= 0.0)
    {
      return "TableConfig::criticalMinDelta must be finite and > 0.";
    }
    if (!std::isfinite(cfg.criticalMaxDelta) || cfg.criticalMaxDelta <= cfg.criticalMinDelta)
    {
      return "TableConfig::criticalMaxDelta must be finite and > criticalMinDelta.";
    }
  }
  if (!std::isfinite(cfg.maxOrbitAngle) || cfg.maxOrbitAngle <= 0.0)
  {
    return "TableConfig::maxOrbitAngle must be finite and > 0.";
  }
  if (!std::isfinite(cfg.maxAngleStep) || cfg.maxAngleStep <= 0.0)
  {
    return "TableConfig::maxAngleStep must be finite and > 0.";
  }
  if (!std::isfinite(cfg.maxDeltaU) || cfg.maxDeltaU <= 0.0)
  {
    return "TableConfig::maxDeltaU must be finite and > 0.";
  }
  if (!std::isfinite(cfg.bMaxMargin) || cfg.bMaxMargin < 0.0)
  {
    return "TableConfig::bMaxMargin must be finite and >= 0.";
  }
  return "";
}

std::string validateGeodesicTableConfigs(const SceneConfig &scene, const TableConfig &table)
{
  if (const std::string err = validateSceneConfig(scene); !err.empty())
  {
    return err;
  }
  if (const std::string err = validateTableConfig(table); !err.empty())
  {
    return err;
  }

  const double boundaryBMax =
      scene.worldSize / std::sqrt(1.0 - scene.rBH / scene.worldSize) - table.bMaxMargin;
  const double effectiveBMax = std::min(table.bMax, boundaryBMax);
  if (effectiveBMax <= table.bMin)
  {
    return "Effective table upper bound (min(bMax, boundaryBMax)) must be > bMin.";
  }
  return "";
}

void validateGeodesicTableConfigsOrThrow(const SceneConfig &scene, const TableConfig &table)
{
  const std::string err = validateGeodesicTableConfigs(scene, table);
  if (!err.empty())
  {
    throw std::invalid_argument(err);
  }
}

} // namespace bh
