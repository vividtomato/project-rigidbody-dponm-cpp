#ifndef COLLIDE_H
#define COLLIDE_H

#include "RigidBody.h"

#define MAX_CONTACTS 100

class Contact {
public:
    RigidBody* a;       // тело, содержащее вершину
    RigidBody* b;       // тело, содержащее грань
    double p[3];        // положение вершины в мировых координатах
    double n[3];        // нормаль к грани, направленная наружу
};

const double THRESHOLD = 1e-6;

void computePointVelocity(RigidBody* body, double point[3], double result[3]);
bool isColliding(Contact* contact);
void resolveCollision(Contact* contact, double epsilon);

#endif