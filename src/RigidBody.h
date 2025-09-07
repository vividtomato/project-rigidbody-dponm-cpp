#ifndef RIGIDBODY_H
#define RIGIDBODY_H

class RigidBody {
public:
    double mass;               // Масса тела
    double inertia[9];         // Тензор инерции (в локальной системе)
    double inv_inertia[9];     // Обратный тензор инерции

    double x[3];               // Координаты центра масс
    double q[4];               // Кватернион
    double P[3];               // Линейный импульс
    double L[3];               // Угловой момент

    double R[9];               // Матрица поворота (в глобальной системе)
    double gl_inertia[9];      // Тензор инерции (в глобальной системе)
    double v[3];               // Линейная скорость
    double omega[3];           // Угловая скорость

    double force[3];           // Суммарная сила
    double torque[3];          // Суммарный момент

    double vertices[8][3];     // Вершины
    double halfExtents[3];     // Половины рёбер (для упрощения подсчёта)

    void setRigidBody(double mass, const double inertia[9], const double inv_inertia[9], double hx, double hy, double hz);
    void updateVertices();
};

#endif // RIGIDBODY_H