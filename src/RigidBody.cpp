#include <cstring>
#include "RigidBody.h"
#include "Functions.h"

void RigidBody::setRigidBody(double mass, const double inertia[9], const double inv_inertia[9], double hx, double hy, double hz) { //Инициализация тела
    this->mass = mass;
    memcpy(this->inertia, inertia, 9 * sizeof(double));
    memcpy(this->inv_inertia, inv_inertia, 9 * sizeof(double));
    memset(x, 0, 3 * sizeof(double));
    memset(R, 0, 9 * sizeof(double));
    q[0] = 1.0;
    q[1] = q[2] = q[3] = 0;
    QuaternionToMatrix(q, R);
    memset(P, 0, 3 * sizeof(double));
    memset(L, 0, 3 * sizeof(double));
    memset(force, 0, 3 * sizeof(double));
    memset(torque, 0, 3 * sizeof(double));
    memset(v, 0, 3 * sizeof(double));
    memset(omega, 0, 3 * sizeof(double));
    halfExtents[0] = hx;
    halfExtents[1] = hy;
    halfExtents[2] = hz;
    updateVertices();
}

void RigidBody::updateVertices() { //Обновление положения вершин
    double sign[8][3] = {
        {-1, -1, -1}, 
        { 1, -1, -1},
        {-1,  1, -1}, 
        { 1,  1, -1},
        {-1, -1,  1},  
        { 1, -1,  1}, 
        {-1,  1,  1}, 
        { 1,  1,  1} 
    };

    for (int i = 0; i < 8; i++) {
        double local[3] = {
            sign[i][0] * halfExtents[0],
            sign[i][1] * halfExtents[1],
            sign[i][2] * halfExtents[2]
        };
        multiplyMatrixVector3(R, local, vertices[i]);
        addVectors(vertices[i], x, vertices[i]);
    }
}