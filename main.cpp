#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <fstream>

double f(double x) {
    return std::cos(std::cos(2.0 * x - 4.0));
}

double spline_value(double x_val,
                    const std::vector<double>& x,
                    const std::vector<double>& a_coef,
                    const std::vector<double>& b_coef,
                    const std::vector<double>& c_all,
                    const std::vector<double>& d_coef) {
    int n = x.size();
    int seg = 0;
    if (x_val <= x[0]) seg = 0;
    else if (x_val >= x[n - 1]) seg = n - 2;
    else {
        for (int i = 0; i < n - 1; ++i) {
            if (x_val >= x[i] && x_val <= x[i + 1]) {
                seg = i;
                break;
            }
        }
    }
    double dx = x_val - x[seg];
    return a_coef[seg]
           + b_coef[seg] * dx
           + c_all[seg] * dx * dx / 2.0
           + d_coef[seg] * dx * dx * dx / 6.0;
}

int main() {
    std::cout << std::fixed << std::setprecision(6);

    int N;
    std::cout << "Natural cubic spline interpolation\n";
    std::cout << "Function: f(x) = cos(cos(2x - 4))\n";
    std::cout << "Enter number of nodes N (N >= 2): ";
    std::cin >> N;

    if (N < 2) {
        std::cerr << "Error: N must be >= 2\n";
        return 1;
    }

    double a = -4.0;
    double b =  4.0;
    double step = (b - a) / (N - 1);

    std::vector<double> x(N), y(N);
    for (int i = 0; i < N; ++i) {
        x[i] = a + i * step;
        y[i] = f(x[i]);
    }

    std::cout << "Nodes are generated using formula (b - a) / (N - 1)\n";
    std::cout << "Where N --> number of nodes\n";
    std::cout << "\nInterpolation nodes on [-4;4]:\n";
    for (int i = 0; i < N; ++i) {
        std::cout << "x[" << i << "] = " << x[i] << "\n";
    }

    std::cout << "\nFunction values f_i = f(x_i):\n";
    for (int i = 0; i < N; ++i) {
        std::cout << "f[" << i << "] = f(" << x[i] << ") = "
                  << "cos(cos(2*" << x[i] << " - 4)) = "
                  << "cos(cos(" << 2*x[i] - 4 << ")) = " << y[i] << "\n";
    }

    std::vector<double> h(N - 1);
    std::cout << "\nSteps h_i:\n";
    for (int i = 0; i < N - 1; ++i) {
        h[i] = x[i + 1] - x[i];
        std::cout << "h[" << i + 1 << "] = x[" << i + 1 << "] - x[" << i
                  << "] = " << x[i + 1] << " - " << x[i]
                  << " = " << h[i] << "\n";
    }

    std::cout << "\nBuilding system for coefficients c_i:\n";
    std::cout << "Natural boundary conditions:\n";
    std::cout << "   1) c0 = 0, c" << (N - 1) << " = 0\n";
    std::cout << "   2) h_i * c_{i-1} + 2 * c_i * (h_i + h_{i+1}) + h_{i+1} * c_{i+1}"
              << " = 6 * ((f_{i+1} - f_i) / h_{i+1} - (f_i - f_{i-1}) / h_i)\n\n";

    int m = N - 2;
    if (m == 0) {
        std::cout << "Only two nodes: spline degenerates to a straight line.\n";
        return 0;
    }

    std::vector<double> a_tr(m), b_tr(m), c_tr(m), d_tr(m);

    for (int eq = 0; eq < m; ++eq) {
        int i = eq + 1;
        double hL = h[i - 1];
        double hR = h[i];

        a_tr[eq] = hL;
        b_tr[eq] = 2.0 * (hL + hR);
        c_tr[eq] = hR;
        d_tr[eq] = 6.0 * ((y[i + 1] - y[i]) / hR - (y[i] - y[i - 1]) / hL);

        std::cout << "Equation for node i = " << i << ":\n";
        std::cout << "h" << i << "*c" << (i - 1)
                  << " + 2(h" << i << " + h" << (i + 1) << ")*c" << i
                  << " + h" << (i + 1) << "*c" << (i + 1)
                  << " = 6*((f[" << i + 1 << "]-f[" << i << "])/h" << (i + 1)
                  << " - (f[" << i << "]-f[" << i - 1 << "])/h" << i << ")\n";

        std::cout << "=> " << hL << "*c" << (i - 1)
                  << " + " << 2*(hL + hR) << "*c" << i
                  << " + " << hR << "*c" << (i + 1)
                  << " = " << d_tr[eq] << "\n\n";
    }

    std::vector<double> alpha(m), beta(m);
    alpha[0] = -c_tr[0] / b_tr[0];
    beta[0]  =  d_tr[0] / b_tr[0];

    for (int i = 1; i < m; ++i) {
        double denom = a_tr[i] * alpha[i - 1] + b_tr[i];
        alpha[i] = -c_tr[i] / denom;
        beta[i]  = (d_tr[i] - a_tr[i] * beta[i - 1]) / denom;
    }

    std::vector<double> c_all(N);
    c_all[0] = 0.0;
    c_all[N-1] = 0.0;
    c_all[N-2] = beta[m-1];

    for (int i = m - 2; i >= 0; --i) {
        c_all[i + 1] = alpha[i] * c_all[i + 2] + beta[i];
    }

    std::cout << "Solution of the system (values of c_i):\n";
    for (int i = 0; i < N; ++i) {
        std::cout << "c" << i << " = " << c_all[i] << "\n";
    }
    std::cout << "\n";

    std::vector<double> d_coef(N - 1);
    std::cout << "Computing d_i = (c_i - c_{i-1}) / h_i:\n";
    for (int i = 1; i < N; ++i) {
        d_coef[i - 1] = (c_all[i] - c_all[i - 1]) / h[i - 1];
        std::cout << "d" << i << " = (c" << i << " - c" << (i - 1)
                  << ") / h" << i << " = (" << c_all[i]
                  << " - " << c_all[i - 1] << ") / " << h[i - 1]
                  << " = " << d_coef[i - 1] << "\n";
    }
    std::cout << "\n";

    std::vector<double> b_coef(N - 1);
    std::cout << "Computing b_i using formula:\n";
    std::cout << "b_i = (h_i/2)*c_{i-1} - (h_i^2/6)*d_i + (f_i - f_{i-1}) / h_i\n\n";

    for (int i = 1; i < N; ++i) {
        double hi = h[i - 1];
        double term1 = hi / 2.0 * c_all[i - 1];
        double term2 = hi * hi / 6.0 * d_coef[i - 1];
        double term3 = (y[i] - y[i - 1]) / hi;

        b_coef[i - 1] = term1 - term2 + term3;

        std::cout << "b" << i << " = "
                  << "(" << hi << "/2)*c" << (i - 1)
                  << " - (" << hi << "^2/6)*d" << i
                  << " + (f[" << i << "]-f[" << i - 1 << "])/" << hi << "\n";
        std::cout << "     = " << term1 << " - " << term2
                  << " + " << term3 << " = " << b_coef[i - 1] << "\n\n";
    }

    std::vector<double> a_coef(N - 1);
    std::cout << "a_i = f_{i-1}:\n";
    for (int i = 1; i < N; ++i) {
        a_coef[i - 1] = y[i - 1];
        std::cout << "a" << i << " = f[" << (i - 1)
                  << "] = " << a_coef[i - 1] << "\n";
    }
    std::cout << "\n";

    std::cout << "Final table of spline coefficients:\n";
    std::cout << "Interval\t[a,b]\t\ta_i\t\tb_i\t\tc_i\t\td_i\n";

    for (int i = 0; i < N - 1; ++i) {
        std::cout << "s" << (i + 1) << "\t[" << x[i] << "; " << x[i + 1]
                  << "]\t" << a_coef[i] << "\t" << b_coef[i]
                  << "\t" << c_all[i] << "\t" << d_coef[i] << "\n";
    }
    std::cout << "\n";

    std::cout << "Spline formula:\n";
    std::cout << "s_i = a_i + b_i * (x - x_i) + (c_i / 2) * (x - x_i)^2 + (d_i / 6) * (x - x_i)^3\n\n";

    for (int i = 0; i < N - 1; ++i) {
        std::cout << "s" << (i + 1) << "(x) = "
                  << a_coef[i]
                  << " + " << b_coef[i] << " * (x - " << x[i] << ")"
                  << " + " << c_all[i] / 2.0 << " * (x - " << x[i] << ")^2"
                  << " + " << d_coef[i] / 6.0 << " * (x - " << x[i] << ")^3,\t";
        std::cout << x[i] << " <= x <= " << x[i + 1] << "\n";
    }

    std::ofstream file("spline_data.csv");
    file << "x;f(x);s(x)\n";

    int points = 400;
    for (int k = 0; k <= points; ++k) {
        double xx = a + (b - a) * k / static_cast<double>(points);
        double fx = f(xx);
        double sx = spline_value(xx, x, a_coef, b_coef, c_all, d_coef);
        file << xx << ";" << fx << ";" << sx << "\n";
    }

    file.close();
    std::cout << "Data saved to spline_data.csv\n";

    return 0;
}
