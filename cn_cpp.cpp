#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <fstream> 
#include <sstream> 
#include <chrono>
#include <Eigen/Dense>
#include <Eigen/LU> 

using namespace std;
using namespace Eigen;
using namespace std::chrono;

// --- Solución exacta ---
double u_exacta(double x, double t, double alpha) {
    const double pi = M_PI;
    return exp(- (pi * pi) * alpha * t) * sin(pi * x);
}

// --- Crank-Nicolson Solver ---
void crank_nicolson_solver(double alpha, int m, double k, double t_max, int scenario_id) {
    // ⏱️ INICIO DEL CRONÓMETRO
    auto t_start = high_resolution_clock::now();

    const double l = 1.0;
    double h = l / m;
    int M_pts = m - 1;
    double lambda_cn = alpha * k / (h * h);
    int N_steps = static_cast<int>(floor(t_max / k));

    VectorXd U = VectorXd::Zero(M_pts);
    MatrixXd A = MatrixXd::Zero(M_pts, M_pts);
    MatrixXd B = MatrixXd::Zero(M_pts, M_pts);

    double diag_A = 1.0 + lambda_cn;
    double off_diag_A = -lambda_cn / 2.0;
    double diag_B = 1.0 - lambda_cn;
    double off_diag_B = lambda_cn / 2.0;

    for (int i = 0; i < M_pts; ++i) {
        A(i, i) = diag_A;
        B(i, i) = diag_B;
        if (i > 0) {
            A(i, i - 1) = off_diag_A;
            B(i, i - 1) = off_diag_B;
        }
        if (i < M_pts - 1) {
            A(i, i + 1) = off_diag_A;
            B(i, i + 1) = off_diag_B;
        }
    }

    // Condición inicial (u(x, 0) = sin(pi*x))
    for (int i = 0; i < M_pts; ++i) {
        U(i) = sin(M_PI * h * (i + 1));
    }

    FullPivLU<MatrixXd> lu_A(A);
    double final_error = 0.0;

    // Evolución temporal
    for (int j = 1; j <= N_steps; ++j) {
        VectorXd b = B * U;
        U = lu_A.solve(b);

        if (j == N_steps) {
            double t = j * k;
            double current_error_sum = 0.0;
            
            for (int i = 0; i < M_pts; ++i) {
                double x_i = h * (i + 1);
                double u_ex = u_exacta(x_i, t, alpha);
                current_error_sum += abs(U(i) - u_ex);
            }
            
            final_error = current_error_sum / (M_pts + 2);
        }
    }

    // ⏱️ FIN DEL CRONÓMETRO
    auto t_end = high_resolution_clock::now();
    duration<double> duration = t_end - t_start;
    double tiempo_total = duration.count();

    // 4. Escritura a CSV
    ofstream csv_file(R"(resultados_rendimiento.csv)", ios::app);
    
    if (csv_file.is_open()) {
        csv_file << scenario_id << ",C++ (Eigen/OpenBLAS)," 
                 << m << "," << fixed << setprecision(6) << h << "," 
                 << scientific << setprecision(4) << k << "," 
                 << N_steps << "," << final_error << "," 
                 << fixed << setprecision(6) << tiempo_total << "\n";
        csv_file.close();
    } else {
        cerr << "Error: No se pudo abrir el archivo CSV." << endl;
    }
}

int main(int argc, char* argv[]) {
    // 💥 CORRECCIÓN: Se esperan 5 argumentos + el nombre del programa (argc=6)
    if (argc < 6) { 
        cerr << "Uso: ./cn_cpp <alpha> <m> <k> <t_max> <id_escenario>" << endl;
        return 1;
    }

    double alpha = stod(argv[1]);
    int m = stoi(argv[2]);
    double k = stod(argv[3]);
    double t_max = stod(argv[4]);
    int id = stoi(argv[5]);

    crank_nicolson_solver(alpha, m, k, t_max, id);

    return 0;
}