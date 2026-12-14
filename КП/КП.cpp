#include <iostream>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>
#include <map>

using namespace std;
using function = double (*)(double x, double y, double z); // указатель на функцию (для задания правой части уравнения)

// умножение плотной матрицы на вектор
void matrix_vector(vector<double> &res, const vector<vector<double>> &A, const vector<double> &v)
{
    size_t n = v.size();

    fill(res.begin(), res.end(), 0.);

    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j)
            res[i] += A[i][j] * v[i];
}

struct Node // узел (координаты узла в 3D)
{
    int num; // глобальный номер узла
    double x, y, z; // координаты узла

    inline static int NodesTotal = 0; // кол-во уникальных узлов в поданной на вход сетке
    inline static map<int, int> NodesMesh; // словарь: [глоб. номер "бездырочной" сетки] <-> [порядковый реальный номер узла]

    // Node() : x(0), y(0), z(0) {}
    Node(int _num, double x, double y, double z) : x(x), y(y), z(z)
    {
        // т.к. элементы по умолчанию нумеруются по сетке без "дырок", приходится ставить в соответствие "бездырочный" номер реальному порядковому
        if (!NodesMesh.contains(_num)) 
            NodesMesh[_num] = NodesTotal++;
         
        num = NodesMesh[_num];  // причём нумеруются с нуля, чтобы не приходилось всякий раз вычитать единичку
    }
};

// конечный элемент (прямоугольный параллелепипед из восьми узлов на регулярной сетке)
class FiniteRectangularParallelepiped
{
    FiniteRectangularParallelepiped() = delete; // на всякий пожарный во избежание своей же невнимательности
public:
    int num; // номер конечного элемента в сетке (нумеруются в порядке поступления)
    vector<Node> Nodes; // 8 узлов прямоугольного параллелепипеда
    FiniteRectangularParallelepiped(int num, const vector<double> &OX, const vector<double> &OY, const vector<double> &OZ, const vector<int> &Coords,
        int ny, int nz) : num(num)
    {
        Nodes.reserve(8);

        // Coords - координаты узлов в виде номеров соответствующих координат [x1, x2, y1, y2, z1, z2]
        int x1 = Coords[1] - 1, x2 = Coords[2] - 1, // -1 для последующего обращения к OX, OY, OZ
            y1 = Coords[3] - 1, y2 = Coords[4] - 1,
            z1 = Coords[5] - 1, z2 = Coords[6] - 1;

        int k = ny * nz; // чтобы не вычислять повторно
        
        Nodes.push_back(Node(x1 * k + y1 * nz + z1 + 1, OX[x1], OY[y1], OZ[z1])); // 1 1 1
        Nodes.push_back(Node(x1 * k + y1 * nz + z2 + 1, OX[x1], OY[y1], OZ[z2])); // 1 1 2
        Nodes.push_back(Node(x1 * k + y2 * nz + z1 + 1, OX[x1], OY[y2], OZ[z1])); // 1 2 1
        Nodes.push_back(Node(x1 * k + y2 * nz + z2 + 1, OX[x1], OY[y2], OZ[z2])); // 1 2 2
        Nodes.push_back(Node(x2 * k + y1 * nz + z1 + 1, OX[x2], OY[y1], OZ[z1])); // 2 1 1
        Nodes.push_back(Node(x2 * k + y1 * nz + z2 + 1, OX[x2], OY[y1], OZ[z2])); // 2 1 2
        Nodes.push_back(Node(x2 * k + y2 * nz + z1 + 1, OX[x2], OY[y2], OZ[z1])); // 2 2 1
        Nodes.push_back(Node(x2 * k + y2 * nz + z2 + 1, OX[x2], OY[y2], OZ[z2])); // 2 2 2
    }

    inline static vector<double> b_local = vector<double>(8); // локальный вектор правой части b^
    inline static vector<vector<double>> A_local = vector<vector<double>>(8, vector<double>(8)); // локальная плотная A^ = G^ + M^
    inline static vector<vector<double>> M_8 = // локальная M (нужна г.о. для локального вектора правой части)
    {
        { 8 / 216. },
        { 4 / 216., 8 / 216. },
        { 4 / 216., 2 / 216., 8 / 216. },
        { 2 / 216., 4 / 216., 4 / 216., 8 / 216. },
        { 4 / 216., 2 / 216., 2 / 216., 1 / 216., 8 / 216. },
        { 2 / 216., 4 / 216., 1 / 216., 2 / 216., 4 / 216., 8 / 216. },
        { 2 / 216., 1 / 216., 4 / 216., 2 / 216., 4 / 216., 2 / 216., 8 / 216. },
        { 1 / 216., 2 / 216., 2 / 216., 4 / 216., 2 / 216., 4 / 216., 4 / 216., 8 / 216. },
    }; // заранее программой перебрал по формулам (6.18), (6.20) из учебника и удалил верхний треугольник, т.к. матрица симметрична

    inline static const vector<vector<double>> G_1{ { 1., -1. }, { -1., 1. } };
    inline static const vector<vector<double>> M_1{ { 2. / 6., 1. / 6. }, { 1. / 6., 2. / 6. } };

    // функции обращения к элементам локальных матриц 2х2 (0 <= i <= 7):
    // -> ((i - 1) mod 2) + 1
    int mu(int i)
    {
        return i % 2;
    }
    // -> ([(i - 1) / 2] mod 2) + 1
    int nu(int i)
    {
        return (i / 2) % 2;
    }
    // -> [(i - 1) / 4] + 1 (ips - ipsilon - ипсилон, которая на y (игрек) похожа)
    int ips(int i)
    {
        return i / 4;
    }

    void FillLocals(function f, double lambda, double gamma)
    {
        auto M_local{M_8}; // копия

        vector<double> f_local(8); // вектор значений функции в узлах КЭ
        
        double h_x = abs(Nodes[0].x - Nodes[7].x),
               h_y = abs(Nodes[0].y - Nodes[7].y),
               h_z = abs(Nodes[0].z - Nodes[7].z);
        
        double h = h_x * h_y * h_z; // чтобы не вычислять повторно

        int m_i = 0, n_i = 0, ips_i = 0;
        int m_j = 0, n_j = 0, ips_j = 0;

        for (int i = 0; i < 8; ++i)
        {
            const Node &node = Nodes[i]; // чтобы не переобращаться
            f_local[i] = f(node.x, node.y, node.z);
             
            m_i = mu(i), n_i = nu(i), ips_i = ips(i); // чтобы не вычислять повторно

            for (int j = 0; j < i; ++j) // матрица А^ = G^ + M^, очевидно, симметрична
            {
                M_local[i][j] *= h; // умножается с записью, чтобы не умножать повторно при вычислении b^

                m_j = mu(j), n_j = nu(j), ips_j = ips(j); // чтобы не вычислять повторно

                A_local[i][j] = lambda *
                                (h_y * h_z * G_1[m_i][m_j] * M_1[n_i][n_j] * M_1[ips_i][ips_j] / h_x +
                                 h_x * h_z * M_1[m_i][m_j] * G_1[n_i][n_j] * M_1[ips_i][ips_j] / h_y +
                                 h_x * h_y * M_1[m_i][m_j] * M_1[n_i][n_j] * G_1[ips_i][ips_j] / h_z); // вклад матрицы G^

                // A_local[i][j] += gamma * h_x * h_y * h_z * M_1[m_i][m_j] * M_1[n_i][n_j] * M_1[ips_i][ips_j]; // матрица G^ + М^
                A_local[i][j] += gamma * M_local[i][j]; // + вклад матрицы M^
                A_local[j][i] = A_local[i][j];
            }
        }

        matrix_vector(b_local, M_local, f_local);
    }
};

// трёхмерная разсчётная область из прямоугольных параллелепипедов
class FiniteRectangularParallelepipedMesh
{
    int nx, ny, nz; // количество "засечек" на осях
public:
    int N; // кол-во конечных элементов (прямоугольных параллелепипедов)
    vector<FiniteRectangularParallelepiped> FiniteElems;

    FiniteRectangularParallelepipedMesh() : N(0), nx(0), ny(0), nz(0) {}
    FiniteRectangularParallelepipedMesh(int N, int nx, int ny, int nz) : N(N), nx(nx), ny(ny), nz(nz)
    {
        FiniteElems.reserve(N);
    }

    void set_data(int _N, int _nx, int _ny, int _nz)
    {
        N = _N, nx = _nx, ny = _ny, nz = _nz;
        FiniteElems.reserve(N);
    }

    void AddElem(int num, const vector<double> &OX, const vector<double> &OY, const vector<double> &OZ, const vector<int> &Coords)
    {
        FiniteElems.push_back(FiniteRectangularParallelepiped(num, OX, OY, OZ, Coords, ny, nz));
    }
};

class GlobalMatrix
{
public:
    int size;
    vector<vector<double>> Matrix;
    GlobalMatrix(int size) : size(size), Matrix(size, vector<double>(size)) {}
};

// чтение строки чисел (заведомо одного типа)
template <typename T>
void read_vector(ifstream &f_in, vector<T> &v, int n) 
{
    for (int i = 0; i < n; ++i)
        f_in >> v[i];
}

// чтение узлов и формирование сетки конечных элементов (прямоугольных параллелепипедов)
void read_input(string filename, FiniteRectangularParallelepipedMesh &W)
{
    // кол-во узлов по осям, кол-во конечных элементов
    vector<int> N(4);

    ifstream f_in(filename);

    read_vector(f_in, N, 4);

    int nx = N[0], ny = N[1], nz = N[2], n = N[3];
    W.set_data(n, nx, ny, nz);

    vector<double> OX(nx), OY(ny), OZ(nz); // координаты сетки

    read_vector(f_in, OX, nx);
    read_vector(f_in, OY, ny);
    read_vector(f_in, OZ, nz);

    vector<int> ParallelepipedCoords(7);

    for (int i = 0; i < n; ++i)
    {
        read_vector(f_in, ParallelepipedCoords, 7);
        W.AddElem(i, OX, OY, OZ, ParallelepipedCoords);
    }

    f_in.close();
}

void sborka(FiniteRectangularParallelepipedMesh &W, GlobalMatrix &A, vector<double> &b, function f)
{
    int n = W.N; // кол-во конечных элементов в сети
    int n_i = 0, n_j = 0; // глобальные номера узлов (в нумерации с нуля!)
    for (int k = 0; k < n; ++k)
    {
        FiniteRectangularParallelepiped &Elem = W.FiniteElems[k]; // ссылка на текущий элемент, чтобы не повторять операции обращения к элементам
        Elem.FillLocals(f, 1., 1.); // заполнение локальной матрицы элемента
        for (int i = 0; i < 8; ++i)
        {
            n_i = Elem.Nodes[i].num;

            b[n_i] += Elem.b_local[i]; // вклад в глобальный вектор правой части

            A.Matrix[n_i][n_i] += Elem.A_local[i][i]; // вклад в диагональ

            for (int j = 0; j < i; ++j)
            {
                n_j = Elem.Nodes[j].num;
                A.Matrix[n_i][n_j] += Elem.A_local[i][j]; // вклад в треугольники глобальной матрицы
                A.Matrix[n_j][n_i] = A.Matrix[n_i][n_j];
            }
        }
    }
}

// тут был Рояк и оставил нижеследующее:
/*
class LocalMatrix
{
public:
    vector<vector<double>> data;
    LocalMatrix(int size) : data(size, vector<double>(size, 0.0)) {}
};

class BaseMatrix
{
public:
    int Size;
    virtual void Multiply(const vector<double> &vec, vector<double> &result) = 0;
    virtual void SetPortrait(vector<vector<int>> &neighbours) = 0;
    virtual void AddLocal(const LocalMatrix &localMatrix, vector<int> dofIndices) = 0;
};


class FiniteElementMeshRoyak
{
public:
    virtual int GetNumberOfElements() = 0;
    virtual int GetNumberOfNodes() = 0;
    virtual int GetNumberOfDofs() = 0;
    virtual vector<int> GetElementNodes(int elementIndex) = 0;
    virtual vector<int> GetElementDofs(int elementIndex) = 0;
    virtual Node GetNodeCoordinates(int nodeIndex) = 0;
    void CreatePortrait(vector<vector<int>> &portrait)
    {
        vector<set<int>> neighbours(GetNumberOfDofs());
        for (int i = 0; i < GetNumberOfElements(); ++i)
        {
            vector<int> elementDofs = GetElementDofs(i);
            for (size_t j = 0; j < elementDofs.size(); ++j)
                for (size_t k = 0; k < elementDofs.size(); ++k)
                    neighbours[elementDofs[j]].insert(elementDofs[k]);
        }
        portrait.resize(neighbours.size());
        for (int i = 0; i < portrait.size(); ++i)
            portrait[i].assign(neighbours[i].begin(), neighbours[i].end());
    }
    virtual vector<pair<int, int>> GetEdges(int elementIndex) = 0;
    virtual int NumberOfDofOnEdge(int elementIndex, int edgeIndex) = 0;
    virtual int NumberOfDofOnNode(int elementIndex, int node) = 0;
    virtual int NumberOfDofOnElement(int elementIndex) = 0;
    virtual void SetNodeDofOnElement(int element, int node, const vector<int> &nodeDofs) = 0;
    virtual void SetEdgeDofOnElement(int element, int edge, const vector<int> &edgeDofs) = 0;

    virtual LocalMatrix &&GetLocalMatrix(int elementIndex) = 0;

    void EnumerateDofs()
    {
        int dofCounter = 0;
        {//узловые неизвестные
            vector<int> dofIndices(GetNumberOfNodes(), -1);
            for (int i = 0; i < GetNumberOfElements(); ++i)
            {
                vector<int> elementNodes = GetElementNodes(i);
                for (size_t j = 0; j < elementNodes.size(); ++j)
                {
                    if (dofIndices[elementNodes[j]] == -1)
                        dofIndices[elementNodes[j]] =
                        dofCounter += NumberOfDofOnNode(i, elementNodes[j]);
                    vector<int> dofs(NumberOfDofOnNode(i, elementNodes[j]));
                    for (int k = 0; k < dofs.size(); ++k)
                        dofs[k] = dofIndices[elementNodes[j]] + k;
                    SetNodeDofOnElement(i, elementNodes[j], dofs);
                }
            }
        }
        { // реберные
            map<pair<int, int>, int> dofIndices(GetNumberOfNodes(), -1);
            for (int i = 0; i < GetNumberOfElements(); ++i)
            {
                auto edges = GetEdges(i);
                auto nodes = GetElementNodes(i);
                for (int edgenum = 0; edgenum < edges.size(); ++edgenum)
                {
                    pair<int, int> edgeKey = { nodes[edges[edgenum].first],nodes[edges[edgenum].second] };
                    edgeKey = { min(edgeKey.first, edgeKey.second), max(edgeKey.first, edgeKey.second) };
                    if (dofIndices.find(edgeKey) == dofIndices.end())
                    {
                        dofIndices[edgeKey] = dofCounter;
                        dofCounter += NumberOfDofOnEdge(i, edgenum);
                    }
                    vector<int> dofs(NumberOfDofOnEdge(i, edgenum));
                    for (int k = 0; k < dofs.size(); ++k)
                        dofs[k] = dofIndices[edgeKey] + k;
                    // Здесь нужно установить dofs для ребра на элементе
                    SetEdgeDofOnElement(i, edgenum, dofs);
                }
            }
        }
        //осталось занумеровать внутренние неизвестные
    }
};
*/

int main()
{
    FiniteRectangularParallelepipedMesh W;

    return 0;
}