#include "bh/render/SceneTracer.h"

#include <cmath>

#include "bh/Constants.h"
#include "bh/physics/Ray.h"

namespace bh
{

SceneTracer::SceneTracer(
    const GeodesicTable &table,
    const IntegratorConfig &fallbackIntegrator)
    : table_(table),
      evaluator_(table),
      fallbackIntegrator_(fallbackIntegrator)
{
}

TraceResult SceneTracer::trace(const Vec3 &pos, const Vec3 &dir) const
{
  const EvaluatedTrajectory traj = evaluator_.evaluate(pos, dir);
  if (!traj.isValid())
  {
    return traceWithFallback(pos, dir);
  }

  // 軌道面が赤道面 z = 0 と完全に一致する場合、交差角による点判定ができないため RK4 へフォールバック
  if (std::abs(traj.e1().z()) < 1e-12 && std::abs(traj.e2().z()) < 1e-12)
  {
    return traceWithFallback(pos, dir);
  }

  const SceneConfig &scene = table_.scene();
  const double uIn = 1.0 / scene.rAccretionIn;
  const double uOut = 1.0 / scene.rAccretionOut;

  // 赤道面 z(travelAngle) = r(travelAngle) * (cos(travelAngle)*e1.z + sin(travelAngle)*e2.z) = 0
  // となる最初の交差角 firstCrossAngle を [0, pi) に正規化する
  double firstCrossAngle = std::atan2(-traj.e1().z(), traj.e2().z());
  while (firstCrossAngle < 0.0)
  {
    firstCrossAngle += constants::kPi;
  }
  while (firstCrossAngle >= constants::kPi)
  {
    firstCrossAngle -= constants::kPi;
  }

  // 軌道終端まで半周（kPi）おきにすべての赤道面交差角を走査し、光子球近傍の高次リングも含めて判定する
  const double maxTravelAngle = traj.maxTravelAngle();
  for (double travelAngle = firstCrossAngle; travelAngle <= maxTravelAngle; travelAngle += constants::kPi)
  {
    double uHit = 0.0;
    if (!traj.evalU(travelAngle, uHit))
    {
      break;
    }

    // 降着円盤の半径判定を u = 1/r のまま実行し、ヒット時のみ 3D 座標（1/u）を計算する
    if (uHit >= uOut && uHit <= uIn)
    {
      TraceResult result;
      result.hitDisk = true;
      result.model = traj.model();
      result.outcome = traj.outcome();
      result.hitPosition = traj.positionFromU(travelAngle, uHit);
      result.color = Vec3(255.0, 100.0, 0.0);
      return result;
    }
  }

  TraceResult result;
  result.hitDisk = false;
  result.model = traj.model();
  result.outcome = traj.outcome();
  if (result.outcome == RayOutcome::Escaped)
  {
    result.escapeDir = traj.escapeDirection();
  }
  // Phase 2 の背景色は既存の黒を維持（Phase 3 で escapeDir を用いた背景評価を接続予定）
  result.color = Vec3(0.0, 0.0, 0.0);
  return result;
}

TraceResult SceneTracer::traceWithFallback(const Vec3 &pos, const Vec3 &dir) const
{
  Ray ray(pos, dir, table_.scene(), fallbackIntegrator_);
  ray.mainLoop();

  TraceResult result;
  result.color = ray.color();
  result.hitDisk = (result.color.x() > 0.0 || result.color.y() > 0.0 || result.color.z() > 0.0);
  result.model = TrajectoryModel::Fallback;
  result.outcome = RayOutcome::Captured;
  return result;
}

} // namespace bh
