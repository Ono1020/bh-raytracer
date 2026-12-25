#include "bh/math/Vec3.h"

namespace bh
{

Vec3::Vec3() : e{0.0, 0.0, 0.0}
{
}

Vec3::Vec3(double e0, double e1, double e2) : e{e0, e1, e2}
{
}

void Vec3::displayInfo() const
{
  std::cout << e[0] << ", " << e[1] << ", " << e[2] << std::endl;
}

} // namespace bh
