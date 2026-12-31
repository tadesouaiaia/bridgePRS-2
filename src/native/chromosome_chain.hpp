#pragma once
#include "correlated.hpp"
#include <Eigen/Dense>

namespace bridge::chain {
// Rows are markers, columns are populations. The first column is the target.
struct Region {
    Eigen::MatrixXd z;
    vector<Eigen::MatrixXd> ld;
};
struct Draws {
    vector<Eigen::VectorXd> mean;
    Eigen::MatrixXd corr, sd, first, last;
    int retained=0;
    double global=0;
};
Draws sample(const vector<Region>& regions, const ChainOptions& options, int chromosome);
}
