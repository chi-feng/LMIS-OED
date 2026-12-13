// Checks that one ExpectedInformationEstimator object can be evaluated more than once.
//
// Evaluate() takes all its random numbers from the global RandomGenerator, so after
// RandomGenerator::SetSeed(s) its result is determined by the seed, the design and the settings.
// The checks below compare such results exactly, on the 4-D linear-Gaussian model with one
// parameter of interest, for LMIS and for prior sampling:
//
//   1. an estimator that evaluated another design before gives the same EIG as a new one;
//   2. with reusePriorSamples, the first evaluation has nothing to reuse and gives the same
//      EIG as without the flag;
//   3. with reusePriorSamples, a later evaluation keeps the prior samples, but generates the
//      data for its own design: its EIG does not depend on the design evaluated before.
//
// Exits with status 1 if a check fails.

#include <cstdio>
#include <iostream>
#include <memory>

#include <Eigen/Core>

#include "ExpectedInformationEstimator.h"
#include "SimpleExperiment.h"
#include "RandomGenerator.h"

using namespace std;
using Eigen::VectorXd;

static int failures = 0;

static shared_ptr<ExpectedInformationEstimator> NewEstimator(const bool useMIS)
{
  auto experiment = make_shared<SimpleExperiment>(4, 1, 0.4);
  auto estimator  = make_shared<ExpectedInformationEstimator>(experiment);
  estimator->N                = 100;
  estimator->M1               = 20;
  estimator->M2               = 20;
  estimator->useMIS           = useMIS; // otherwise prior sampling
  estimator->useSortHeuristic = true;
  estimator->showProgressBar  = false;
  return estimator;
}

static double Evaluate(const shared_ptr<ExpectedInformationEstimator>& estimator, const long seed, const double design)
{
  RandomGenerator::SetSeed(seed);
  return estimator->Evaluate(VectorXd::Constant(1, design));
}

static void Check(const bool passed, const char *method, const char *what, const double a, const double b)
{
  printf("%s %-14s %s (%.16g, %.16g)\n", passed ? "ok  " : "FAIL", method, what, a, b);
  failures += passed ? 0 : 1;
}

int main()
{
  cout.setstate(ios_base::failbit); // the estimator reports its progress on cout

  for (const bool useMIS : { true, false }) {
    const char *method = useMIS ? "LMIS" : "prior sampling";

    // 1. seed 3, design 0.8 on a new estimator, and on one that evaluated design 0.6 before
    double fresh = Evaluate(NewEstimator(useMIS), 3, 0.8);
    auto   used  = NewEstimator(useMIS);
    Evaluate(used, 2, 0.6);
    double repeated = Evaluate(used, 3, 0.8);
    Check(repeated == fresh, method, "second evaluation equals that of a new estimator", fresh, repeated);

    // 2. the same first evaluation with reusePriorSamples set
    auto reusing = NewEstimator(useMIS);
    reusing->reusePriorSamples = true;
    double first = Evaluate(reusing, 3, 0.8);
    Check(first == fresh, method, "first evaluation with reusePriorSamples equals that without", fresh, first);

    // 3. prior samples of seed 3 kept for a second evaluation (seed 5, design 0.8), after design 0.2 or 0.6
    double second[2];
    for (int k = 0; k < 2; ++k) {
      auto estimator = NewEstimator(useMIS);
      Evaluate(estimator, 3, k == 0 ? 0.2 : 0.6);
      estimator->reusePriorSamples = true;
      second[k] = Evaluate(estimator, 5, 0.8);
    }
    Check(second[0] == second[1], method, "evaluation with reused samples does not depend on the previous design", second[0], second[1]);

    auto redrawing = NewEstimator(useMIS);
    Evaluate(redrawing, 3, 0.2);
    double redrawn = Evaluate(redrawing, 5, 0.8);
    Check(second[0] != redrawn, method, "evaluation with reused samples differs from one with new samples", second[0], redrawn);
  }

  printf("%d check(s) failed\n", failures);
  return failures == 0 ? 0 : 1;
}
