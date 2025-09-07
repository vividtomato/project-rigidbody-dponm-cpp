#ifndef FUNCTIONS_H
#define FUNCTIONS_H

void multiplyMatrixVector3(double* matrix, double* vector, double* result);
void multiplyMatrix3(double* matrix1, double* matrix2, double* result);

void normalizeQuaternion(double* quaternion);
void multiplyQuaternion(double* quaternion1, double* quaternion2, double* result);

void ArrayToState(RigidBody *rb, double *y);
void StateToArray(RigidBody *rb, double *y);

void ddtStateToArray(RigidBody *rb, double *xdot);
void Star(const double vector[3], double result[9]);

void QuaternionToMatrix(const double q[4], double R[9]);
void matrixToQuaternion(const double m[9], double q[4]);

double dotProduct(double* vector1, double* vector2);
void crossProduct(double* a, double* b, double* result);
void addVectors(double* vector1, double* vector2, double* result);
void subtractVectors(double* vector1, double* vector2, double* result);
void scaleVector(double* vector, double scalar, double* result);

void angleToQuaternion(double angleDegrees, double q[4]);
void computePlaneNormal(double angleDegrees, double normal[3]);

#endif // FUNCTIONS_H