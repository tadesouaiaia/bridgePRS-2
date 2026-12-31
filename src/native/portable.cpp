// The portable build uses the same bundled linear algebra on every platform.
#ifndef BRIDGE_SYSTEM_LAPACK
#include <Eigen/Dense>
#include <stdexcept>
#include <vector>
using M=Eigen::MatrixXd;
std::vector<double> portableInverse(const std::vector<double>& a,int n){
    Eigen::Map<const M> m(a.data(),n,n);
    Eigen::PartialPivLU<M> lu(m);
    if((lu.matrixLU().diagonal().array()==0).any())throw std::runtime_error("Singular ridge matrix");
    M inv=lu.inverse();
    if(!inv.allFinite())throw std::runtime_error("Nonfinite ridge inverse");
    return std::vector<double>(inv.data(),inv.data()+inv.size());
}
void portableEigen(const M& a,Eigen::VectorXd& w,M& z){
    Eigen::SelfAdjointEigenSolver<M> solve(a);
    if(solve.info()!=Eigen::Success)throw std::runtime_error("LD eigensolver failed");
    w=solve.eigenvalues();
    z=solve.eigenvectors();
}
#endif
