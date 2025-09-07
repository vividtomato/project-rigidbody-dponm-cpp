#include "RigidBody.h"
#include "Functions.h"
#include "Collide.h"
#include <GL/glut.h>
#include <GL/glu.h>
#include <GL/gl.h>
#include <cstring>
#include <math.h>
#include <stdio.h>

#define STATE_SIZE 13
#define NBODIES 2
#define epsilon 1
const int WINDOW_WIDTH = 800;
const int WINDOW_HEIGHT = 600;

double currentTime = 0.0;
double dt = 1.0 / 120.0;
double* xCurrent = new double[STATE_SIZE * NBODIES];
RigidBody* Bodies = new RigidBody[NBODIES];

typedef void (*DerivFunc)(double t, double x[], double xdot[]);

double planeAngleDegrees = 10.0;
double planeNormal[3];

void ode(double x0[], double xEnd[], int len, double t0, double t1, DerivFunc dxdt) { //RK4
    double dt = t1 - t0;
    double* k1 = new double[len];
    double* k2 = new double[len];
    double* k3 = new double[len];
    double* k4 = new double[len];
    double* temp = new double[len];

    dxdt(t0, x0, k1);
    for (int i = 0; i < len; i++)
        temp[i] = x0[i] + 0.5 * dt * k1[i];
    dxdt(t0 + 0.5 * dt, temp, k2);

    for (int i = 0; i < len; i++)
        temp[i] = x0[i] + 0.5 * dt * k2[i];
    dxdt(t0 + 0.5 * dt, temp, k3);

    for (int i = 0; i < len; i++)
        temp[i] = x0[i] + dt * k3[i];
    dxdt(t0 + dt, temp, k4);

    for (int i = 0; i < len; i++) {
        xEnd[i] = x0[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }

    delete[] k1;
    delete[] k2;
    delete[] k3;
    delete[] k4;
    delete[] temp;
}

void computeBoxInertia(double mass, double x, double y, double z, double inertia[9], double inv_inertia[9]) { //Инерция для инициализации
    double Ixx = (mass / 12.0) * (y * y + z * z);
    double Iyy = (mass / 12.0) * (x * x + z * z);
    double Izz = (mass / 12.0) * (x * x + y * y);
    memset(inertia, 0, 9 * sizeof(double));
    inertia[0] = Ixx;
    inertia[4] = Iyy;
    inertia[8] = Izz;
    double invIxx = Ixx == 0 ? 0 : 1.0 / Ixx;
    double invIyy = Iyy == 0 ? 0 : 1.0 / Iyy;
    double invIzz = Izz == 0 ? 0 : 1.0 / Izz;
    memset(inv_inertia, 0, 9 * sizeof(double));
    inv_inertia[0] = invIxx;
    inv_inertia[4] = invIyy;
    inv_inertia[8] = invIzz;
}

void ArrayToBodies(double x[]) {
    for (int i = 0; i < NBODIES; i++) {
        ArrayToState(&Bodies[i], &x[i * STATE_SIZE]);
    }
}

void BodiesToArray(double x[]) {
    for (int i = 0; i < NBODIES; i++) {
        StateToArray(&Bodies[i], &x[i * STATE_SIZE]);
    }
}

void ComputeForceAndTorque(double t, RigidBody* rb) {
    rb->force[0] = 0;
    rb->force[1] = 0;
    rb->force[2] = (rb->mass < 1e6) ? -1.62 * rb->mass : 0; //Симуляция на Луне
    rb->torque[0] = 0;
    rb->torque[1] = 0;
    rb->torque[2] = 0;
}

void dxdt(double t, double x[], double xdot[]) { 
    ArrayToBodies(x);
    for (int i = 0; i < NBODIES; i++) {
        ComputeForceAndTorque(t, &Bodies[i]);
        ddtStateToArray(&Bodies[i], &xdot[i * STATE_SIZE]);
    }
}

int findClosestVertex(double* outDistance, double norm) { // Вспомогательная функция (новая)
    int minIndex = 0;
    double minDist = 1e10;

    for (int i = 0; i < 8; i++) {
        double dist = dotProduct(planeNormal, Bodies[0].vertices[i]) / norm;
        if (dist < minDist) {
            minDist = dist;
            minIndex = i;
        }
    }
    *outDistance = minDist;
    return minIndex;
}

double findContactTime(double t0, double t1) { // Бисекция
    double* f_i = new double[STATE_SIZE * NBODIES];

    // Длина нормали для расстояния
    double norm = sqrt(planeNormal[0] * planeNormal[0] + planeNormal[1] * planeNormal[1] + planeNormal[2] * planeNormal[2]);

    ode(xCurrent, f_i, STATE_SIZE * NBODIES, t0, t1, dxdt);
    ArrayToBodies(f_i);
    Bodies[0].updateVertices(); // Распаковываем следующее состояние

    // Ищем лучшее время для самой низкой вершины (но отслеживаем все для спорных случаев)
    double left = t0;
    double right = t1;
    double bestTime = t1;
    double bestDist = 1e10;
    int stagnationCounter = 0;
    const int maxStagnation = dt / 1e-4; // Максимальное количество итераций без улучшения (или лучше константой?)
    double minDist = 1e10; // Для поиска соответствующего расстояния

    while (1) {
        double mid = 0.5 * (left + right);
        ode(xCurrent, f_i, STATE_SIZE * NBODIES, t0, mid, dxdt);
        ArrayToBodies(f_i);
        Bodies[0].updateVertices(); // Распаковка для mid

        double dist;
        findClosestVertex(&dist, norm);
        minDist = dist;

        // Проверка на улучшение (меньшее расстояние)
        if (fabs(minDist) < fabs(bestDist)) {
            bestDist = minDist;
            bestTime = mid;
            stagnationCounter = 0;
        } else {
            stagnationCounter++;
            if (stagnationCounter > maxStagnation) {
                printf("%.16g, %.16g, %.16g, %.16g\n", left, right, minDist, bestDist); // Отладочная проверка корректности
                break;
            }
        }
        // Меняем границы интервала в зависимости от знака расстояния
        if (minDist < 0.0) {
            right = mid;
        } else {
            left = mid;
        }
    }
    delete[] f_i;
    return bestTime;
}

void checkCollisions() {
    Bodies[0].updateVertices();
    Contact* contacts = new Contact[8];
    int ncontacts = 0;

    // Длина нормали
    double norm = sqrt(planeNormal[0]*planeNormal[0] + planeNormal[1]*planeNormal[1] + planeNormal[2]*planeNormal[2]);
    double dist;
    findClosestVertex(&dist, norm);

    for (int i = 0; i < 8; i++) {
        double distance = dotProduct(Bodies[0].vertices[i], planeNormal) / norm;

        if (distance == dist) { // Заносим одновременные касания (строго одновременно)
            Contact& c = contacts[ncontacts++];
            c.a = &Bodies[0];
            c.b = &Bodies[1];
            for (int j = 0; j < 3; j++) {
                c.p[j] = Bodies[0].vertices[i][j];
                c.n[j] = planeNormal[j];
            }
        }
    }

    bool had_collision;
    do {
        had_collision = false;
        for (int i = 0; i < ncontacts; i++) {
            if (isColliding(&contacts[i])) {
                resolveCollision(&contacts[i], epsilon);
                had_collision = true;
            }
        }
        BodiesToArray(xCurrent);
    } while (had_collision);
    delete[] contacts;
}

void update(int) {
    double* xNext = new double[STATE_SIZE * NBODIES];
    double tStart = currentTime;
    double tEnd = currentTime + dt;

    ode(xCurrent, xNext, STATE_SIZE * NBODIES, tStart, tEnd, dxdt);
    ArrayToBodies(xNext);
    Bodies[0].updateVertices(); // Распаковка на следующем шаге

    // Длина нормали для расстояния
    double norm = sqrt(planeNormal[0] * planeNormal[0] + planeNormal[1] * planeNormal[1] + planeNormal[2] * planeNormal[2]);

    // Ищем вершину, ближайшую к плоскости
    double minDistance = 1e10;
    int minIndex;
    minIndex = findClosestVertex(&minDistance, norm);

    // Если тело физически близко и движется к плоскости
    if (minDistance < 0) { // ОГРОМНЫЙ вопрос на условие
        double v[3];
        computePointVelocity(&Bodies[0], Bodies[0].vertices[minIndex], v);
        double vrel = dotProduct(planeNormal, v) / norm;

        if (vrel < 0.0) { // Сближение
            double contactTime = findContactTime(tStart, tEnd);
            ode(xCurrent, xNext, STATE_SIZE * NBODIES, tStart, contactTime, dxdt);
            memcpy(xCurrent, xNext, STATE_SIZE * NBODIES * sizeof(double));
            ArrayToBodies(xCurrent);
            Bodies[0].updateVertices();
            currentTime = contactTime;
            checkCollisions();

            // Принудительное подолжение симуляции (против "залипания"). Но это вообще правильно?
            ode(xCurrent, xNext, STATE_SIZE * NBODIES, currentTime, currentTime + 1e-15, dxdt);
            memcpy(xCurrent, xNext, STATE_SIZE * NBODIES * sizeof(double));
            ArrayToBodies(xCurrent);
            currentTime = currentTime + 1e-15;
        }
    } else {
        // Контакта нет или тело не движется к плоскости
        memcpy(xCurrent, xNext, STATE_SIZE * NBODIES * sizeof(double));
        ArrayToBodies(xCurrent);
        currentTime = tEnd;
    }
    delete[] xNext;
    glutPostRedisplay();
    glutTimerFunc(int(dt * 1000), update, 0);
}

void DrawBody(const RigidBody& body) {
    glPushMatrix();
    glTranslatef(body.x[0], body.x[1], body.x[2]);
    GLfloat rotation[16] = {
        (GLfloat)body.R[0], (GLfloat)body.R[3], (GLfloat)body.R[6], 0,
        (GLfloat)body.R[1], (GLfloat)body.R[4], (GLfloat)body.R[7], 0,
        (GLfloat)body.R[2], (GLfloat)body.R[5], (GLfloat)body.R[8], 0,
        0, 0, 0, 1
    };
    glMultMatrixf(rotation);
    GLfloat color[4], ambcolor[4];
    if (body.mass < 1e6) {
        color[0] = 0.6f; color[1] = 0.2f; color[2] = 0.1f; color[3] = 1.0f;
        ambcolor[0] = 0.3f; ambcolor[1] = 0.1f; ambcolor[2] = 0.05f; ambcolor[3] = 1.0f;
        glScalef(1.0f, 0.5f, 0.2f);
        glMaterialfv(GL_FRONT, GL_AMBIENT, ambcolor);
        glMaterialfv(GL_FRONT, GL_DIFFUSE, color);
        glutSolidCube(1.0);
    } else {
        glDisable(GL_LIGHTING);
        glLineWidth(1.0f);
        float size = 5.0f;
        int gridSize = 10;
        float step = size * 2.0f / gridSize;
        glColor3f(1.0f, 1.0f, 1.0f);
        glBegin(GL_LINES);
        for (int i = 0; i <= gridSize; i++) {
            float pos = -size + i * step;
            glVertex3f(pos, -size, 0.0f);
            glVertex3f(pos, size, 0.0f);
            glVertex3f(-size, pos, 0.0f);
            glVertex3f(size, pos, 0.0f);
        }
        glEnd();
        glEnable(GL_LIGHTING);
    }
    glPopMatrix();
}

void RenderScene() {
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();
    gluPerspective(45.0, (double)WINDOW_WIDTH / WINDOW_HEIGHT, 0.1, 200.0);
    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity();
    double eyeX = 5.0;
    double eyeY = 0.0;
    double eyeZ = 3.0;
    double centerX = 0.0;
    double centerY = 0.0;
    double centerZ = 0.0;
    double upX = planeNormal[0];
    double upY = planeNormal[1];
    double upZ = planeNormal[2];
    gluLookAt(eyeX, eyeY, eyeZ, centerX, centerY, centerZ, upX, upY, upZ);
    GLfloat light_position[] = {(GLfloat)eyeX, (GLfloat)eyeY, (GLfloat)eyeZ, 1.0};
    GLfloat light_color[] = {1.0, 1.0, 1.0, 1.0};
    glLightfv(GL_LIGHT0, GL_POSITION, light_position);
    glLightfv(GL_LIGHT0, GL_DIFFUSE, light_color);
    DrawBody(Bodies[0]);
    DrawBody(Bodies[1]);
    glutSwapBuffers();
}

void initGL() {
    glClearColor(0.0f, 0.0f, 0.0f, 1.0f);
    glEnable(GL_DEPTH_TEST);
    glEnable(GL_LIGHTING);
    glEnable(GL_LIGHT0);
}

int main(int argc, char** argv) {
    if (argc > 1) {
        planeAngleDegrees = atof(argv[1]);
        if (planeAngleDegrees < 0 || planeAngleDegrees > 90) {
            perror("Invalid angle. Must be between 0 and 90. Using default value of 10 degrees.\n");
            planeAngleDegrees = 10.0;
        }
    }

    glutInit(&argc, argv);
    glutInitDisplayMode(GLUT_DOUBLE | GLUT_RGB | GLUT_DEPTH);
    glutInitWindowSize(WINDOW_WIDTH, WINDOW_HEIGHT);
    glutCreateWindow("Rigid Body Simulation");
    initGL();

    double* inertia = new double[9];
    double* inv_inertia = new double[9];

    computeBoxInertia(0.01, 1.0, 0.5, 0.2, inertia, inv_inertia);
    Bodies[0].setRigidBody(0.01, inertia, inv_inertia, 0.5, 0.25, 0.1);
    Bodies[0].x[0] = 0.0;
    Bodies[0].x[1] = 0.0;
    Bodies[0].x[2] = 4.0;
    Bodies[0].v[0] = 0.0;
    Bodies[0].v[1] = 0.0;
    Bodies[0].v[2] = 0.0;
    QuaternionToMatrix(Bodies[0].q, Bodies[0].R);

    double planeQuaternion[4];
    computePlaneNormal(planeAngleDegrees, planeNormal);
    angleToQuaternion(planeAngleDegrees, planeQuaternion);
    computeBoxInertia(1e6, 100.0, 100.0, 0.1, inertia, inv_inertia);
    Bodies[1].setRigidBody(1e6, inertia, inv_inertia, 50.0, 50.0, 0.5);
    Bodies[1].x[0] = 0.0;
    Bodies[1].x[1] = 0.0;
    Bodies[1].x[2] = 0.0;
    Bodies[1].v[0] = 0.0;
    Bodies[1].v[1] = 0.0;
    Bodies[1].v[2] = 0.0;
    memcpy(Bodies[1].q, planeQuaternion, 4 * sizeof(double));
    QuaternionToMatrix(Bodies[1].q, Bodies[1].R);

    delete[] inertia;
    delete[] inv_inertia;

    BodiesToArray(xCurrent);
    glutDisplayFunc(RenderScene);
    glutTimerFunc(0, update, 0);
    glutMainLoop();
    delete[] xCurrent;
    delete[] Bodies;
    return 0;
}