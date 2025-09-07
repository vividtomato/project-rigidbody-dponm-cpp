#include <math.h>
#include <cstring>

#include "RigidBody.h"
#include "Functions.h"

void multiplyMatrixVector3(double* matrix, double* vector, double* result) {
    double tmp[3] = { 0 }; 

    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            tmp[i] += vector[j] * matrix[i * 3 + j];
        }
    }
    memcpy(result, tmp, 3 * sizeof(double));
}

void multiplyMatrix3(double* matrix1, double* matrix2, double* result) {
    double tmp[3 * 3] = { 0 };

    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            for (int k = 0; k < 3; k++) {
                tmp[3 * i + j] += matrix1[3 * i + k] * matrix2[3 * k + j];
            }
        }
    }
    memcpy(result, tmp, 9 * sizeof(double));
}

void normalizeQuaternion(double* quaternion) {
    double norm = 0;

    for (int i = 0; i < 4; i++) {
        norm += quaternion[i] * quaternion[i];
    }
    norm = sqrt(norm);
    if (norm != 0) {
        for (int i = 0; i < 4; i++) {
            quaternion[i] /= norm;
        }
    }
}

void multiplyQuaternion(double* quaternion1, double* quaternion2, double* result) {
    double tmp[4] = { 0 };

    tmp[0] = quaternion1[0] * quaternion2[0] - quaternion1[1] * quaternion2[1] - quaternion1[2] * quaternion2[2] - quaternion1[3] * quaternion2[3];
    tmp[1] = quaternion1[0] * quaternion2[1] + quaternion1[1] * quaternion2[0] + quaternion1[2] * quaternion2[3] - quaternion1[3] * quaternion2[2];
    tmp[2] = quaternion1[0] * quaternion2[2] - quaternion1[1] * quaternion2[3] + quaternion1[2] * quaternion2[0] + quaternion1[3] * quaternion2[1];
    tmp[3] = quaternion1[0] * quaternion2[3] + quaternion1[1] * quaternion2[2] - quaternion1[2] * quaternion2[1] + quaternion1[3] * quaternion2[0];

    memcpy(result, tmp, 4 * sizeof(double));
}

void transpose3(double* matrix, double* result) {
    double tmp[9] = { 0 };
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            tmp[j * 3 + i] = matrix[i * 3 + j];
        }
    }
    memcpy(result, tmp, 9 * sizeof(double));
}

void QuaternionToMatrix(const double q[4], double R[9]) {
    double s = q[0];
    double x = q[1], y = q[2], z = q[3];

    R[0] = 1 - 2 * (y * y + z * z);
    R[1] = 2 * (x * y - s * z);
    R[2] = 2 * (x * z + s * y);

    R[3] = 2 * (x * y + s * z);
    R[4] = 1 - 2 * (x * x + z * z);
    R[5] = 2 * (y * z - s * x);

    R[6] = 2 * (x * z - s * y);
    R[7] = 2 * (y * z + s * x);
    R[8] = 1 - 2 * (x * x + y * y);
}

void matrixToQuaternion(const double m[9], double q[4]) {
    double tr = m[0] + m[4] + m[8];

    if (tr >= 0) {
        double s = sqrt(tr + 1);
        q[0] = 0.5 * s;
        s = 0.5 / s;
        q[1] = (m[5] - m[7]) * s; // i
        q[2] = (m[6] - m[2]) * s; // j
        q[3] = (m[1] - m[3]) * s; // k
    } else {
        int i = 0;
        if (m[4] > m[0]) i = 1;
        if (m[8] > m[i * 3 + i]) i = 2;

        switch (i) {
            case 0: {
                double s = sqrt((m[0] - (m[4] + m[8])) + 1);
                q[1] = 0.5 * s; // i
                s = 0.5 / s;
                q[2] = (m[1] + m[3]) * s; // j
                q[3] = (m[6] + m[2]) * s; // k
                q[0] = (m[5] - m[7]) * s; // r
                break;
            }
            case 1: {
                double s = sqrt((m[4] - (m[8] + m[0])) + 1);
                q[2] = 0.5 * s; // j
                s = 0.5 / s;
                q[3] = (m[5] + m[7]) * s; // k
                q[1] = (m[1] + m[3]) * s; // i
                q[0] = (m[6] - m[2]) * s; // r
                break;
            }
            case 2: {
                double s = sqrt((m[8] - (m[0] + m[4])) + 1);
                q[3] = 0.5 * s; // k
                s = 0.5 / s;
                q[1] = (m[6] + m[2]) * s; // i
                q[2] = (m[5] + m[7]) * s; // j
                q[0] = (m[1] - m[3]) * s; // r
                break;
            }
        }
    }
}

void StateToArray(RigidBody *rb, double *y) {
    *y++ = rb->x[0];
    *y++ = rb->x[1];
    *y++ = rb->x[2];

    *y++ = rb->q[0];
    *y++ = rb->q[1];
    *y++ = rb->q[2];
    *y++ = rb->q[3];

    *y++ = rb->P[0];
    *y++ = rb->P[1];
    *y++ = rb->P[2];

    *y++ = rb->L[0];
    *y++ = rb->L[1];
    *y++ = rb->L[2];
}


void ArrayToState(RigidBody *rb, double *y) {
    rb->x[0] = *y++;
    rb->x[1] = *y++;
    rb->x[2] = *y++;

    rb->q[0] = *y++;
    rb->q[1] = *y++;
    rb->q[2] = *y++;
    rb->q[3] = *y++;

    normalizeQuaternion(rb->q);
    QuaternionToMatrix(rb->q, rb->R);

    rb->P[0] = *y++;
    rb->P[1] = *y++;
    rb->P[2] = *y++;

    rb->L[0] = *y++;
    rb->L[1] = *y++;
    rb->L[2] = *y++;

    for (int i = 0; i < 3; i++) {
        rb->v[i] = rb->P[i] / rb->mass;
    }

    double temp1[9], temp2[9];
    multiplyMatrix3(rb->R, rb->inv_inertia, temp1);
    transpose3(rb->R, temp2);
    multiplyMatrix3(temp1, temp2, rb->gl_inertia);
    multiplyMatrixVector3(rb->gl_inertia, rb->L, rb->omega);
}

void Star(const double vector[3], double result[9]) {
    double *r = result;

    *r++ = 0;
    *r++ = -vector[2];
    *r++ = vector[1];

    *r++ = vector[2];
    *r++ = 0;
    *r++ = -vector[0];

    *r++ = -vector[1];
    *r++ = vector[0];
    *r = 0;
}

void ddtStateToArray(RigidBody *rb, double *xdot) {
    *xdot++ = rb->v[0];
    *xdot++ = rb->v[1];
    *xdot++ = rb->v[2];

    double omegaQuat[4] = {0, rb->omega[0], rb->omega[1], rb->omega[2]};
    double qdot[4];
    multiplyQuaternion(omegaQuat, rb->q, qdot);

    for (int i = 0; i < 4; i++) {
        qdot[i] *= 0.5;
    }

    *xdot++ = qdot[0];
    *xdot++ = qdot[1];
    *xdot++ = qdot[2];
    *xdot++ = qdot[3];

    *xdot++ = rb->force[0];
    *xdot++ = rb->force[1];
    *xdot++ = rb->force[2];

    *xdot++ = rb->torque[0];
    *xdot++ = rb->torque[1];
    *xdot = rb->torque[2];
}

double dotProduct(double* vector1, double* vector2) {
    return (vector1[0] * vector2[0] + vector1[1] * vector2[1] + vector1[2] * vector2[2]);
}

void crossProduct(double* a, double* b, double* result) {
    double tmp[3];
    tmp[0] = a[1] * b[2] - a[2] * b[1];
    tmp[1] = a[2] * b[0] - a[0] * b[2];
    tmp[2] = a[0] * b[1] - a[1] * b[0];
    memcpy(result, tmp, 3 * sizeof(double));
}

void addVectors(double* vector1, double* vector2, double* result) {
    double tmp[3];
    tmp[0] = vector1[0] + vector2[0];
    tmp[1] = vector1[1] + vector2[1];
    tmp[2] = vector1[2] + vector2[2];
    memcpy(result, tmp, 3 * sizeof(double));
}

void subtractVectors(double* vector1, double* vector2, double* result) {
    double tmp[3];
    tmp[0] = vector1[0] - vector2[0];
    tmp[1] = vector1[1] - vector2[1];
    tmp[2] = vector1[2] - vector2[2];
    memcpy(result, tmp, 3 * sizeof(double));
}

void scaleVector(double* vector, double scalar, double* result) {
    double tmp[3];
    tmp[0] = vector[0] * scalar;
    tmp[1] = vector[1] * scalar;
    tmp[2] = vector[2] * scalar;
    memcpy(result, tmp, 3 * sizeof(double));
}

//Вспомогательные функции для плоскости (работа с градусами)
void angleToQuaternion(double degrees, double q[4]) {
    double rad = degrees * M_PI / 180.0;
    q[0] = cos(rad / 2.0); 
    q[1] = sin(rad / 2.0); 
    q[2] = 0.0;               
    q[3] = 0.0;              
}

void computePlaneNormal(double degrees, double normal[3]) {
    double rad = degrees * M_PI / 180.0;
    normal[0] = 0.0;
    normal[1] = -sin(rad); 
    normal[2] = cos(rad);
}