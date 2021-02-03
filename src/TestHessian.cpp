// https://nlopt.readthedocs.io/en/latest/NLopt_Tutorial/#example-in-c

#include <memory>
#include <string>
#include <iostream>
#include <iomanip>
#include <fstream>

#include <Eigen/Core>
#include "Utilities.h"
#include "RandomGenerator.h"

#include <math.h>
// #include <nlopt.h>

#include <nlopt.hpp>

using namespace Eigen;
using namespace Utilities;

int count = 0;
double myfunc(unsigned n, const double *x, double *grad, void *my_func_data)
{
  ++count;
  if (grad) {
    grad[0] = 0.0;
    grad[1] = 0.5 / sqrt(x[1]);
  }
  return sqrt(x[1]);
}

int main(int argc, char **argv)
{
  auto f = [](const VectorXd& x) {
             return pow(x(0), 2) + x(0) * x(1) + pow(x(1), 3);
           };

  auto H = Hessian(f, VectorXd::Zero(2), 1e-8);

  std::cout << H << std::endl;

  return 0;
}
