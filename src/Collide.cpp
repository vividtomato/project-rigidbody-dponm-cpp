#include "Collide.h"
#include "Functions.h"
#include <stdio.h>

void computePointVelocity(RigidBody* body, double point[3], double result[3]) {
    double r[3];
    subtractVectors(point, body->x, r);
    crossProduct(body->omega, r, r);
    addVectors(body->v, r, result);
}

bool isColliding(Contact* c) {
    double padot[3], pbdot[3];
    double relativeVelocity[3];
    computePointVelocity(c->a, c->p, padot);
    computePointVelocity(c->b, c->p, pbdot);
    subtractVectors(padot, pbdot, relativeVelocity);
    double vrel = dotProduct(c->n, relativeVelocity);
    if (vrel > THRESHOLD) 
        return false; //Отдаляются
    if (vrel > -THRESHOLD) 
        return false; //Покой
    return true; 
}

void resolveCollision(Contact* contact, double epsilon) {

    double velocityA[3], velocityB[3];
    double vrel;
    computePointVelocity(contact->a, contact->p, velocityA);
    computePointVelocity(contact->b, contact->p, velocityB);
    double relativeVelocity[3];
    subtractVectors(velocityA, velocityB, relativeVelocity);
    vrel = dotProduct(relativeVelocity, contact->n);

    double* effective_normal = contact->n;
    double ra[3], rb[3];
    subtractVectors(contact->p, contact->a->x, ra);
    subtractVectors(contact->p, contact->b->x, rb);

    double numerator = -(1 + epsilon) * vrel;
    double term1 = 1.0 / contact->a->mass;
    double term2 = 1.0 / contact->b->mass; 
    
    double temp1[3], temp2[3];

    crossProduct(ra, effective_normal, temp1);
    multiplyMatrixVector3(contact->a->gl_inertia, temp1, temp2);
    crossProduct(temp2, ra, temp1);
    double term3 = dotProduct(effective_normal, temp1);

    crossProduct(rb, effective_normal, temp1);
    multiplyMatrixVector3(contact->b->gl_inertia, temp1, temp2);
    crossProduct(temp2, rb, temp1);
    double term4 = dotProduct(effective_normal, temp1);

    double denominator = term1 + term2 + term3 + term4;
    double impulseMagnitude = numerator / denominator;
    
    double impulse[3];
    scaleVector(effective_normal, impulseMagnitude, impulse);

    addVectors(contact->a->P, impulse, contact->a->P);
    subtractVectors(contact->b->P, impulse, contact->b->P);

    double torque[3];
    crossProduct(ra, impulse, torque);
    addVectors(contact->a->L, torque, contact->a->L);
    crossProduct(rb, impulse, torque);
    subtractVectors(contact->b->L, torque, contact->b->L);

    scaleVector(contact->a->P, 1.0 / contact->a->mass, contact->a->v);
    scaleVector(contact->b->P, 1.0 / contact->b->mass, contact->b->v);

    multiplyMatrixVector3(contact->a->gl_inertia, contact->a->L, contact->a->omega);
    multiplyMatrixVector3(contact->b->gl_inertia, contact->b->L, contact->b->omega);
}