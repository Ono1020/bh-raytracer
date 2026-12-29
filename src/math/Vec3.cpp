#include "bh/math/Vec3.h"

namespace bh
{

void Vec3::displayInfo() const
{
  std::cout << e[0] << ", ";
  std::cout << e[1] << ", ";
  std::cout << e[2] << std::endl;
}

} // namespace bh
