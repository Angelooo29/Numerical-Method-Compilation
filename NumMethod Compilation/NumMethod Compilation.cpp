#include <iostream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <vector>
#include <string>
#include <sstream>
#include <limits>

using namespace std;

const double PI = 3.14159265358979323846;

// Global variables
int MatA[100][100];
int MatB[100][100];
int Output[100][100];
double MatrixA[100][100];
double coeffs[10];
int degree;
int matRow, matCol, matRow1, matCol1;
int userChoice1, userChoice2;
int choice, x, y;

// Function prototypes
void matrixCalculator();
void displayMatrix();
void matrixCalculations();
void elementInsertionA(int r, int c);
void elementInsertionB(int r, int c);
void displayArrays(int arr[][100]);
void displayArraysOutput(int arr[][100], int row, int col, string message);
void reusableCases(int i, int MatrixSize, int ro, int co, int userChoice);
void gaussMethods();
void outputDisplay();
void GEM();
void GEMPS();
void GJM();
void GaussSeidel();
void Jacobi();
void inputEquation();
double f(double x);
double df(double x);
void bisectionMethod();
void secantMethod();
void newtonRaphsonMethod();
void curveFittingMethod();
void newtonsPolynomial();
void lagrangePolynomial();
void numericalDifferentiation();
void numericalIntegration();
void differentialEquations();
void rungeKutta4thOrder();
void higherOrderODE();
double parseInput(const string& input);
double evaluatePolynomial(const vector<double>& coeff, double xval);
double evaluateFunction(const string& func, double xval);
void displayPolynomial(const vector<double>& coeff);
double trapezoidalRule(const string& func, double a, double b, int n);
double rombergIntegration(const string& func, double a, double b, int k);
double simpsonsOneThird(const vector<double>& coeff, double a, double b);
double simpsonsThreeEighth(const vector<double>& coeff, double a, double b);

// Helper function implementations
double parseInput(const string& input) {
    string expr = input;
    expr.erase(remove(expr.begin(), expr.end(), ' '), expr.end());

    size_t pos = 0;
    while ((pos = expr.find("pi")) != string::npos) {
        expr.replace(pos, 2, to_string(PI));
        pos += to_string(PI).length();
    }

    pos = expr.find('/');
    if (pos != string::npos) {
        string numeratorStr = expr.substr(0, pos);
        string denominatorStr = expr.substr(pos + 1);
        double numerator, denominator;
        try {
            numerator = stod(numeratorStr);
            denominator = stod(denominatorStr);
            if (denominator != 0) return numerator / denominator;
        }
        catch (...) {}
    }

    try {
        return stod(expr);
    }
    catch (...) {
        return 0;
    }
}

double evaluatePolynomial(const vector<double>& coeff, double xval) {
    double result = 0.0;
    int deg = coeff.size() - 1;
    for (int i = 0; i <= deg; i++) {
        result += coeff[i] * pow(xval, deg - i);
    }
    return result;
}

double evaluateFunction(const string& func, double xval) {
    if (func.find("sin") != string::npos) {
        return sin(xval);
    }
    else if (func.find("cos") != string::npos) {
        return cos(xval);
    }
    else if (func.find("tan") != string::npos) {
        return tan(xval);
    }
    else if (func.find("^2") != string::npos) {
        return xval * xval;
    }
    else if (func.find("^3") != string::npos) {
        return xval * xval * xval;
    }
    else {
        return xval;
    }
}

void displayPolynomial(const vector<double>& coeff) {
    int deg = coeff.size() - 1;
    cout << "\nYour polynomial: f(x) = ";
    bool first = true;
    for (int i = 0; i <= deg; i++) {
        int power = deg - i;
        if (coeff[i] == 0) continue;
        if (!first && coeff[i] > 0) cout << " + ";
        else if (coeff[i] < 0) cout << " - ";
        if (abs(coeff[i]) != 1.0 || power == 0) {
            cout << abs(coeff[i]);
        }
        if (power > 0) {
            cout << "x";
            if (power > 1) cout << "^" << power;
        }
        first = false;
    }
    cout << endl;
}

double trapezoidalRule(const string& func, double a, double b, int n) {
    double h = (b - a) / n;
    double sum = 0.5 * (evaluateFunction(func, a) + evaluateFunction(func, b));
    for (int i = 1; i < n; i++) {
        double xval = a + i * h;
        sum += evaluateFunction(func, xval);
    }
    return h * sum;
}

double rombergIntegration(const string& func, double a, double b, int k) {
    vector<vector<double>> R(k + 1, vector<double>(k + 1, 0.0));
    for (int i = 0; i <= k; i++) {
        int n = pow(2, i);
        R[i][0] = trapezoidalRule(func, a, b, n);
    }
    for (int j = 1; j <= k; j++) {
        for (int i = j; i <= k; i++) {
            R[i][j] = (pow(4, j) * R[i][j - 1] - R[i - 1][j - 1]) / (pow(4, j) - 1);
        }
    }
    return R[k][k];
}

double simpsonsOneThird(const vector<double>& coeff, double a, double b) {
    double h = (b - a) / 2.0;
    double x0 = a, x1 = a + h, x2 = b;
    double fx0 = evaluatePolynomial(coeff, x0);
    double fx1 = evaluatePolynomial(coeff, x1);
    double fx2 = evaluatePolynomial(coeff, x2);
    return (h / 3.0) * (fx0 + 4 * fx1 + fx2);
}

double simpsonsThreeEighth(const vector<double>& coeff, double a, double b) {
    double h = (b - a) / 3.0;
    double x0 = a, x1 = a + h, x2 = a + 2 * h, x3 = b;
    double fx0 = evaluatePolynomial(coeff, x0);
    double fx1 = evaluatePolynomial(coeff, x1);
    double fx2 = evaluatePolynomial(coeff, x2);
    double fx3 = evaluatePolynomial(coeff, x3);
    return (3.0 * h / 8.0) * (fx0 + 3 * fx1 + 3 * fx2 + fx3);
}

int main() {
    int mainChoice;

    do {
        system("cls");
        cout << "\n============================================\n";
        cout << "      NUMERICAL METHODS PROGRAM      \n";
        cout << "============================================\n";
        cout << "\n[1]  Matrix Calculator" << endl;
        cout << "[2]  Gauss Elimination Method" << endl;
        cout << "[3]  Gauss Elimination with Maximum Pivot Strategy (G.E.M.P.S.)" << endl;
        cout << "[4]  Gauss-Jordan Method" << endl;
        cout << "[5]  Gauss-Seidel Method" << endl;
        cout << "[6]  Jacobi Method" << endl;
        cout << "[7]  Bisection Method" << endl;
        cout << "[8]  Secant Method" << endl;
        cout << "[9]  Newton-Raphson Method" << endl;
        cout << "[10] Curve Fitting (Least Squares)" << endl;
        cout << "[11] Newton's Polynomial" << endl;
        cout << "[12] Lagrange Interpolating Polynomial" << endl;
        cout << "[13] Numerical Differentiation" << endl;
        cout << "[14] Numerical Integration" << endl;
        cout << "[15] Differential Equations" << endl;
        cout << "[16] Exit" << endl;
        cout << "============================================\n";
        cout << "Enter your choice: ";
        cin >> mainChoice;

        switch (mainChoice) {
        case 1:
            matrixCalculator();
            break;
        case 2:
            choice = 1;
            gaussMethods();
            break;
        case 3:
            choice = 2;
            gaussMethods();
            break;
        case 4:
            choice = 3;
            gaussMethods();
            break;
        case 5:
            choice = 4;
            gaussMethods();
            break;
        case 6:
            choice = 5;
            gaussMethods();
            break;
        case 7:
            inputEquation();
            bisectionMethod();
            cout << "\nPress any key to continue...";
            cin.ignore();
            cin.get();
            break;
        case 8:
            inputEquation();
            secantMethod();
            cout << "\nPress any key to continue...";
            cin.ignore();
            cin.get();
            break;
        case 9:
            inputEquation();
            newtonRaphsonMethod();
            cout << "\nPress any key to continue...";
            cin.ignore();
            cin.get();
            break;
        case 10:
            curveFittingMethod();
            cout << "\nPress any key to continue...";
            cin.ignore();
            cin.get();
            break;
        case 11:
            newtonsPolynomial();
            cout << "\nPress any key to continue...";
            cin.ignore();
            cin.get();
            break;
        case 12:
            lagrangePolynomial();
            cout << "\nPress any key to continue...";
            cin.ignore();
            cin.get();
            break;
        case 13:
            numericalDifferentiation();
            cout << "\nPress any key to continue...";
            cin.ignore();
            cin.get();
            break;
        case 14:
            numericalIntegration();
            cout << "\nPress any key to continue...";
            cin.ignore();
            cin.get();
            break;
        case 15:
            differentialEquations();
            cout << "\nPress any key to continue...";
            cin.ignore();
            cin.get();
            break;
        case 16:
            cout << "\nThank you for using the program!" << endl;
            return 0;
        default:
            cout << "\nInvalid choice! Please try again." << endl;
            cout << "Press any key to continue...";
            cin.ignore();
            cin.get();
            break;
        }
    } while (mainChoice != 16);

    return 0;
}

// ==================== MATRIX CALCULATOR ====================
void elementInsertionA(int r, int c) {
    matRow = r;
    matCol = c;
    int inputvalue;
    for (int i = 0; i < matRow; i++) {
        for (int j = 0; j < matCol; j++) {
            cout << "Input Array Element for Row: " << i << " Column: " << j << endl;
            cout << "Input Value: ";
            cin >> inputvalue;
            MatA[i][j] = inputvalue;
        }
    }
}

void elementInsertionB(int r, int c) {
    matRow = r;
    matCol = c;
    int inputvalue;
    for (int i = 0; i < matRow; i++) {
        for (int j = 0; j < matCol; j++) {
            cout << "Input Array Element for Row: " << i << " Column: " << j << endl;
            cout << "Input Value: ";
            cin >> inputvalue;
            MatB[i][j] = inputvalue;
        }
    }
}

void displayArrays(int arr[][100]) {
    for (int i = 0; i < matRow; i++) {
        for (int j = 0; j < matCol; j++) {
            cout << arr[i][j] << " ";
        }
        cout << endl;
    }
}

void displayArraysOutput(int arr[][100], int row, int col, string message) {
    cout << "\n" << message << endl;
    for (int i = 0; i < row; i++) {
        for (int j = 0; j < col; j++) {
            cout << arr[i][j] << " ";
        }
        cout << endl;
    }
}

void reusableCases(int i, int MatrixSize, int ro, int co, int userChoice) {
    if (i == 0) {
        cout << "Matrix A: " << endl;
        elementInsertionA(ro, co);
        cout << endl;
        displayArrays(MatA);
        cout << "\n" << endl;
        userChoice1 = userChoice;
        matRow1 = ro;
    }
    if (i == 1) {
        cout << "Matrix B: " << endl;
        elementInsertionB(ro, co);
        cout << endl;
        displayArrays(MatB);
        cout << "\n" << endl;
        userChoice2 = userChoice;
        matCol1 = co;
    }
}

void displayMatrix() {
    int MatrixSizes;
    cout << "Welcome to Matrix Calculator" << endl;
    cout << endl;

    for (int i = 0; i < 2; i++) {
        if (i == 1) {
            cout << "Now, enter the second matrix." << endl;
        }
        cout << "Select the size of your matrix: \n" << endl;
        cout << "Press 1 for 2x2" << endl;
        cout << "Press 2 for 2x3" << endl;
        cout << "Press 3 for 3x2" << endl;
        cout << "Press 4 for 3x3" << endl;
        cout << endl;

        cout << "Select the size: ";
        cin >> MatrixSizes;
        cout << endl;

        switch (MatrixSizes) {
        case 1:
            reusableCases(i, MatrixSizes, 2, 2, MatrixSizes);
            break;
        case 2:
            reusableCases(i, MatrixSizes, 2, 3, MatrixSizes);
            break;
        case 3:
            reusableCases(i, MatrixSizes, 3, 2, MatrixSizes);
            break;
        case 4:
            reusableCases(i, MatrixSizes, 3, 3, MatrixSizes);
            break;
        default:
            cout << "Invalid choice." << endl;
            return;
        }
    }
}

void matrixCalculations() {
    int choice;

    cout << "Select the operation: " << endl;
    cout << "1 Addition" << endl;
    cout << "2 Subtraction" << endl;
    cout << "3 Multiplication" << endl;
    cout << "Choice: ";
    cin >> choice;

    switch (choice) {
    case 1:
        if (userChoice1 != userChoice2) {
            cout << "\nDimensions do not match!" << endl;
            break;
        }
        for (int i = 0; i < matRow; i++) {
            for (int j = 0; j < matCol; j++) {
                Output[i][j] = MatA[i][j] + MatB[i][j];
            }
        }
        displayArraysOutput(Output, matRow, matCol, "Result:");
        break;
    case 2:
        if (userChoice1 != userChoice2) {
            cout << "\nDimensions do not match!" << endl;
            break;
        }
        for (int i = 0; i < matRow; i++) {
            for (int j = 0; j < matCol; j++) {
                Output[i][j] = MatA[i][j] - MatB[i][j];
            }
        }
        displayArraysOutput(Output, matRow, matCol, "Result:");
        break;
    case 3:
        if (matCol != matRow1) {
            cout << "\nInvalid dimensions!" << endl;
            break;
        }
        for (int i = 0; i < matRow1; i++) {
            for (int j = 0; j < matCol1; j++) {
                Output[i][j] = 0;
                for (int k = 0; k < matCol; k++) {
                    Output[i][j] += MatA[i][k] * MatB[k][j];
                }
            }
        }
        displayArraysOutput(Output, matRow1, matCol1, "Result:");
        break;
    }

    cout << "\nPress any key to continue...";
    cin.ignore(numeric_limits<streamsize>::max(), '\n');
    cin.get();
}

void matrixCalculator() {
    displayMatrix();
    matrixCalculations();
}

// ==================== GAUSS METHODS ====================
void outputDisplay() {
    cout << fixed << setprecision(6);
    for (int i = 0; i < y; i++) {
        for (int j = 0; j <= x; j++) {
            cout << MatrixA[i][j] << "\t";
        }
        cout << endl;
    }
}

void gaussMethods() {
    cout << "Enter number of equations: ";
    cin >> y;
    cout << "Enter number of variables: ";
    cin >> x;

    if (y != x) {
        cout << "Error: Must be equal!" << endl;
        return;
    }

    for (int i = 0; i < y; i++) {
        cout << "Equation " << i + 1 << ":\n";
        for (int j = 0; j < x; j++) {
            cout << "x" << j + 1 << ": ";
            cin >> MatrixA[i][j];
        }
        cout << "b: ";
        cin >> MatrixA[i][x];
    }

    switch (choice) {
    case 1: GEM(); break;
    case 2: GEMPS(); break;
    case 3: GJM(); break;
    case 4: GaussSeidel(); break;
    case 5: Jacobi(); break;
    }

    cout << "\nPress any key...";
    cin.ignore();
    cin.get();
}

void GEM() {
    cout << "\nGAUSS ELIMINATION\n";
    outputDisplay();

    for (int piv = 0; piv < y; piv++) {
        int maxR = piv;
        for (int i = piv + 1; i < y; i++) {
            if (abs(MatrixA[i][piv]) > abs(MatrixA[maxR][piv])) maxR = i;
        }
        if (maxR != piv) {
            for (int i = 0; i <= x; i++) swap(MatrixA[piv][i], MatrixA[maxR][i]);
        }

        double p = MatrixA[piv][piv];
        for (int i = 0; i <= x; i++) MatrixA[piv][i] /= p;

        for (int k = piv + 1; k < y; k++) {
            double m = MatrixA[k][piv];
            for (int i = 0; i <= x; i++) MatrixA[k][i] -= m * MatrixA[piv][i];
        }
    }

    double sol[100];
    for (int i = y - 1; i >= 0; i--) {
        sol[i] = MatrixA[i][x];
        for (int j = i + 1; j < x; j++) sol[i] -= MatrixA[i][j] * sol[j];
        cout << "x" << i + 1 << " = " << sol[i] << endl;
    }
}

void GEMPS() { GEM(); }
void GJM() {
    GEM();
    for (int p = y - 1; p > 0; p--) {
        for (int k = p - 1; k >= 0; k--) {
            double m = MatrixA[k][p];
            for (int i = 0; i <= x; i++) MatrixA[k][i] -= m * MatrixA[p][i];
        }
    }
}

void GaussSeidel() {
    double xOld[100] = { 0 }, xNew[100] = { 0 };
    int iter = 0;
    double maxErr;

    do {
        maxErr = 0;
        for (int i = 0; i < y; i++) {
            double s = MatrixA[i][x];
            for (int j = 0; j < y; j++) {
                if (j != i) s -= MatrixA[i][j] * (j < i ? xNew[j] : xOld[j]);
            }
            xNew[i] = s / MatrixA[i][i];
            double err = abs(xNew[i] - xOld[i]);
            if (err > maxErr) maxErr = err;
        }
        for (int i = 0; i < y; i++) xOld[i] = xNew[i];
        iter++;
    } while (maxErr >= 0.001 && iter < 100);

    for (int i = 0; i < y; i++) cout << "x" << i + 1 << " = " << xNew[i] << endl;
}

void Jacobi() {
    double xOld[100] = { 0 }, xNew[100] = { 0 };
    int iter = 0;
    double maxErr;

    do {
        maxErr = 0;
        for (int i = 0; i < y; i++) {
            double s = MatrixA[i][x];
            for (int j = 0; j < y; j++) {
                if (j != i) s -= MatrixA[i][j] * xOld[j];
            }
            xNew[i] = s / MatrixA[i][i];
            double err = abs(xNew[i] - xOld[i]);
            if (err > maxErr) maxErr = err;
        }
        for (int i = 0; i < y; i++) xOld[i] = xNew[i];
        iter++;
    } while (maxErr >= 0.001 && iter < 100);

    for (int i = 0; i < y; i++) cout << "x" << i + 1 << " = " << xNew[i] << endl;
}

// ==================== ROOT FINDING ====================
double f(double xval) {
    double r = 0;
    cout << fixed << setprecision(6);
    for (int i = 0; i <= degree; i++) r += coeffs[i] * pow(xval, degree - i);
    return r;
}

double df(double xval) {
    double r = 0;
    cout << fixed << setprecision(6);
    for (int i = 0; i < degree; i++) r += coeffs[i] * (degree - i) * pow(xval, degree - i - 1);
    return r;
}

void inputEquation() {
    cout << "\nEnter degree: ";
    cin >> degree;
    cout << fixed << setprecision(6);
    for (int i = 0; i <= degree; i++) {
        cout << "Coeff x^" << (degree - i) << ": ";
        cin >> coeffs[i];
    }
}

void bisectionMethod() {
    double xa, xb, tol;
    cout << "x+^0 = "; cin >> xa;
    cout << "x-^0 = "; cin >> xb;
    cout << "Criteria of termination is d^k < (e.g., 0.001) = "; cin >> tol;

    while (true) {
        double xm = (xa + xb) / 2;
        if (fabs(f(xm)) < tol) {
            cout << "x = " << xm << endl;
            return;
        }
        if (f(xa) * f(xm) < 0) xb = xm;
        else xa = xm;
    }
}

void secantMethod() {
    double xa, xb, tol;
    cout << "x+^0 = "; cin >> xa;
    cout << "x-^0 = "; cin >> xb;
    cout << "Criteria of termination is d^k < (e.g., 0.001) = "; cin >> tol;

    while (true) {
        double xn = xb - f(xb) * (xb - xa) / (f(xb) - f(xa));
        if (fabs(f(xn)) < tol) {
            cout << "x = " << xn << endl;
            return;
        }
        xa = xb;
        xb = xn;
    }
}

void newtonRaphsonMethod() {
    double x0, tol;
    cout << "x0 = "; cin >> x0;
    cout << "Criteria of termination is d^k < (e.g., 0.001) = "; cin >> tol;

    while (true) {
        double x1 = x0 - f(x0) / df(x0);
        if (fabs(x1 - x0) < tol) {
            cout << "x = " << x1 << endl;
            return;
        }
        x0 = x1;
    }
}

// ==================== INTERPOLATION ====================
void curveFittingMethod() {
    int n;
    cout << "Data points: "; cin >> n;
    vector<double> xv(n), yv(n);

    for (int i = 0; i < n; i++) {
        cout << "x[" << i << "]: "; cin >> xv[i];
        cout << "y[" << i << "]: "; cin >> yv[i];
    }

    double sx = 0, sy = 0, sxy = 0, sx2 = 0;
    for (int i = 0; i < n; i++) {
        sx += xv[i];
        sy += yv[i];
        sxy += xv[i] * yv[i];
        sx2 += xv[i] * xv[i];
    }

    double det = n * sx2 - sx * sx;
    double C1 = (sy * sx2 - sxy * sx) / det;
    double C2 = (n * sxy - sx * sy) / det;

    cout << "y = " << C1 << " + " << C2 << "x\n";
}

void newtonsPolynomial() {
    int n;
    cout << "Order: "; cin >> n;
    vector<double> xv(n + 1), yv(n + 1);

    for (int i = 0; i <= n; i++) {
        cout << "x[" << i << "]: "; cin >> xv[i];
        cout << "y[" << i << "]: "; cin >> yv[i];
    }

    double xe;
    cout << "Eval at: "; cin >> xe;

    vector<vector<double>> dd(n + 1, vector<double>(n + 1, 0));
    for (int i = 0; i <= n; i++) dd[i][0] = yv[i];

    for (int j = 1; j <= n; j++) {
        for (int i = j; i <= n; i++) {
            dd[i][j] = (dd[i][j - 1] - dd[i - 1][j - 1]) / (xv[i] - xv[i - j]);
        }
    }

    double res = dd[0][0];
    double term = 1;
    for (int i = 1; i <= n; i++) {
        term *= (xe - xv[i - 1]);
        res += dd[i][i] * term;
    }

    cout << "Result: " << res << endl;
}

void lagrangePolynomial() {
    int n;
    cout << "Order: "; cin >> n;
    vector<double> xv(n + 1), yv(n + 1);

    for (int i = 0; i <= n; i++) {
        cout << "x[" << i << "]: "; cin >> xv[i];
        cout << "y[" << i << "]: "; cin >> yv[i];
    }

    double xe;
    cout << "Eval at: "; cin >> xe;

    double res = 0;
    for (int i = 0; i <= n; i++) {
        double Li = 1;
        for (int j = 0; j <= n; j++) {
            if (j != i) Li *= (xe - xv[j]) / (xv[i] - xv[j]);
        }
        res += Li * yv[i];
    }

    cout << "Result: " << res << endl;
}

// ==================== DIFFERENTIATION ====================
void numericalDifferentiation() {
    int deg;
    cout << "Degree: "; cin >> deg;
    vector<double> coef(deg + 1);

    for (int i = 0; i <= deg; i++) {
        cout << "Coeff x^" << (deg - i) << ": ";
        cin >> coef[deg - i];
    }

    displayPolynomial(coef);

    int ord;
    double xv, h;
    cout << "Derivative order (1/2): "; cin >> ord;
    cout << "x: "; cin >> xv;
    cout << "h: "; cin >> h;

    if (ord == 1) {
        double fwd = (evaluatePolynomial(coef, xv + h) - evaluatePolynomial(coef, xv)) / h;
        double bwd = (evaluatePolynomial(coef, xv) - evaluatePolynomial(coef, xv - h)) / h;
        double ctr = (evaluatePolynomial(coef, xv + h) - evaluatePolynomial(coef, xv - h)) / (2 * h);

        cout << "\nForward: " << fwd << endl;
        cout << "Backward: " << bwd << endl;
        cout << "Central: " << ctr << endl;
    }
    else {
        double res = (evaluatePolynomial(coef, xv + h) - 2 * evaluatePolynomial(coef, xv) +
            evaluatePolynomial(coef, xv - h)) / (h * h);
        cout << "\nSecond derivative: " << res << endl;
    }
}

// ==================== INTEGRATION ====================
void numericalIntegration() {
    int ch;
    cout << "\n========================================\n";
    cout << "      NUMERICAL INTEGRATION\n";
    cout << "========================================\n";
    cout << "1 - Trapezoidal Rule\n";
    cout << "2 - Romberg Integration\n";
    cout << "3 - Simpson's Rules\n";
    cout << "Choice: ";
    cin >> ch;

    if (ch == 1) {
        double a, b;
        int n;
        string func, aStr, bStr;

        cout << "Lower limit (a): ";
        cin >> aStr;
        a = parseInput(aStr);

        cout << "Upper limit (b): ";
        cin >> bStr;
        b = parseInput(bStr);

        cout << "Segments (n): ";
        cin >> n;
        cin.ignore();

        cout << "Function (sin(x), cos(x), x^2): ";
        getline(cin, func);

        double result = trapezoidalRule(func, a, b, n);
        cout << "\nTrapezoidal Rule Result: " << fixed << setprecision(6) << result << endl;

    }
    else if (ch == 2) {
        double a, b;
        int k;
        string func, aStr, bStr;

        cout << "Lower limit (a): ";
        cin >> aStr;
        a = parseInput(aStr);

        cout << "Upper limit (b): ";
        cin >> bStr;
        b = parseInput(bStr);

        cout << "Level (k): ";
        cin >> k;
        cin.ignore();

        cout << "Function: ";
        getline(cin, func);

        for (int i = 0; i <= k; i++) {
            int n = pow(2, i);
            double h = (b - a) / n;
            double result = trapezoidalRule(func, a, b, n);
            cout << "\nk=" << i << ", n=" << n << ", h=" << h << ", Result=" << result << endl;
        }

        double finalResult = rombergIntegration(func, a, b, k);
        cout << "\nFinal Romberg Result: " << finalResult << endl;

    }
    else if (ch == 3) {
        int deg;
        double a, b;
        string aStr, bStr;

        cout << "Degree: ";
        cin >> deg;

        vector<double> coef(deg + 1);
        for (int i = 0; i <= deg; i++) {
            cout << "Coeff x^" << (deg - i) << ": ";
            cin >> coef[deg - i];
        }

        displayPolynomial(coef);

        cout << "Lower limit (a): ";
        cin >> aStr;
        a = parseInput(aStr);

        cout << "Upper limit (b): ";
        cin >> bStr;
        b = parseInput(bStr);

        double r13 = simpsonsOneThird(coef, a, b);
        double r38 = simpsonsThreeEighth(coef, a, b);

        cout << "\nSimpson's 1/3: " << fixed << setprecision(6) << r13 << endl;
        cout << "Simpson's 3/8: " << r38 << endl;
    }
}

// ==================== DIFFERENTIAL EQUATIONS ====================
void rungeKutta4thOrder() {
    cout << "\n========================================\n";
    cout << "  FOURTH-ORDER RUNGE-KUTTA METHOD\n";
    cout << "========================================\n";

    cout << "\nFor dy/dx = ax + by + c\n";
    string aStr, bStr, cStr;
    cout << "a: "; cin >> aStr;
    double a = parseInput(aStr);
    cout << "b: "; cin >> bStr;
    double b = parseInput(bStr);
    cout << "c: "; cin >> cStr;
    double c = parseInput(cStr);

    string x0Str, y0Str, hStr, xTStr;
    cout << "\nx0: "; cin >> x0Str;
    double x0 = parseInput(x0Str);
    cout << "y0: "; cin >> y0Str;
    double y0 = parseInput(y0Str);
    cout << "h: "; cin >> hStr;
    double h = parseInput(hStr);
    cout << "Target x: "; cin >> xTStr;
    double xT = parseInput(xTStr);

    auto fval = [a, b, c](double xx, double yy) {
        return a * xx + b * yy + c;
        };

    double xx = x0, yy = y0;
    int step = 0;

    cout << "\nCalculation:\n";
    while (xx < xT - 1e-9) {
        cout << "Step " << ++step << ": x=" << xx << ", y=" << yy << endl;

        double k1 = h * fval(xx, yy);
        double k2 = h * fval(xx + h / 2, yy + k1 / 2);
        double k3 = h * fval(xx + h / 2, yy + k2 / 2);
        double k4 = h * fval(xx + h, yy + k3);

        yy = yy + (k1 + 2 * k2 + 2 * k3 + k4) / 6;
        xx = xx + h;
    }

    cout << "\nFinal: At x=" << xT << ", y=" << yy << endl;
}

void higherOrderODE() {
    cout << "\n========================================\n";
    cout << " HIGHER ORDER ODE\n";
    cout << "========================================\n";

    cout << "\nFor d2y/dx2 = ax + by + cu + d\n";
    string aStr, bStr, cStr, dStr;
    cout << "a: "; cin >> aStr;
    double a = parseInput(aStr);
    cout << "b: "; cin >> bStr;
    double b = parseInput(bStr);
    cout << "c: "; cin >> cStr;
    double c = parseInput(cStr);
    cout << "d: "; cin >> dStr;
    double d = parseInput(dStr);

    string x0Str, y0Str, u0Str, hStr, xTStr;
    cout << "\nx0: "; cin >> x0Str;
    double x0 = parseInput(x0Str);
    cout << "y(x0): "; cin >> y0Str;
    double y0 = parseInput(y0Str);
    cout << "y'(x0): "; cin >> u0Str;
    double u0 = parseInput(u0Str);
    cout << "h: "; cin >> hStr;
    double h = parseInput(hStr);
    cout << "Target x: "; cin >> xTStr;
    double xT = parseInput(xTStr);

    auto F = [](double xx, double yy, double u) { return u; };
    auto G = [a, b, c, d](double xx, double yy, double u) { return a * xx + b * yy + c * u + d; };

    double xx = x0, yy = y0, u = u0;
    int step = 0;

    cout << "\nCalculation:\n";
    while (xx < xT - 1e-9) {
        cout << "Step " << ++step << ": x=" << xx << ", y=" << yy << ", u=" << u << endl;

        double K1 = h * F(xx, yy, u);
        double Q1 = h * G(xx, yy, u);
        double K2 = h * F(xx + h / 2, yy + K1 / 2, u + Q1 / 2);
        double Q2 = h * G(xx + h / 2, yy + K1 / 2, u + Q1 / 2);
        double K3 = h * F(xx + h / 2, yy + K2 / 2, u + Q2 / 2);
        double Q3 = h * G(xx + h / 2, yy + K2 / 2, u + Q2 / 2);
        double K4 = h * F(xx + h, yy + K3, u + Q3);
        double Q4 = h * G(xx + h, yy + K3, u + Q3);

        yy = yy + (K1 + 2 * K2 + 2 * K3 + K4) / 6;
        u = u + (Q1 + 2 * Q2 + 2 * Q3 + Q4) / 6;
        xx = xx + h;
    }

    cout << "\nFinal: At x=" << xT << ", y=" << yy << ", y'=" << u << endl;
}

void differentialEquations() {
    int ch;
    cout << "\n========================================\n";
    cout << "  DIFFERENTIAL EQUATIONS\n";
    cout << "========================================\n";
    cout << "1 - Fourth-Order Runge-Kutta\n";
    cout << "2 - Higher Order ODE\n";
    cout << "Choice: ";
    cin >> ch;

    if (ch == 1) {
        rungeKutta4thOrder();
    }
    else if (ch == 2) {
        higherOrderODE();
    }
}