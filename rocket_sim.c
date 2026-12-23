#include<stdio.h>
#include<stdlib.h>
#include<math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Macro για εξαγωγή συναρτήσεων σε Windows DLL ή Linux/macOS Shared Library */
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT
#endif

/* Δομή που κρατά όλες τις φυσικές και αριθμητικές παραμέτρους της προσομοίωσης */
typedef struct {
    double m0;         // Αρχική Μάζα (kg)
    double T0;         // Ώθηση κινητήρα (N)
    double beta;       // Ρυθμός κατανάλωσης καυσίμου (kg/s)
    double bt;         // Χρόνος λειτουργίας κινητήρα (s)
    double theta_deg;  // Γωνία ανύψωσης σε μοίρες
    double phi_deg;    // Γωνία κατεύθυνσης σε μοίρες
    double g;          // Επιτάχυνση βαρύτητας (m/s^2)
    double rho;        // Πυκνότητα αέρα (kg/m^3)
    double Cd;         // Συντελεστής αεροδυναμικής αντίστασης
    double A;          // Επιφάνεια μετωπικής διατομής (m^2)
    double wx, wy, wz; // Συνιστώσες ταχύτητας ανέμου (m/s)
    double h;          // Χρονικό βήμα ολοκλήρωσης (s)
    int method;        // 0 = Euler, 1 = RK4
}SimParams;

/* Δομή που επιστρέφει τα συγκεντρωτικά μετρικά της πτήσης */
typedef struct {
    int num_steps;      // Πλήθος καταγεγραμμένων σημείων 
    double max_z;       // Μέγιστο Ύψος (m)
    double t_max_z;     // Χρονική στιγμή μέγιστου ύψους (s)
    double t_flight;    // Συνολική διάρκεια πτήσης (s)
    double x_final;     // Τελική συντεταγμένη x στο έδαφος (m)
    double y_final;     // Τελική συντεταγμένη y στο έδαφος (m)
}FlightMetrics;

/**
 * Υπολογίζει το διάνυσμα παραγώγων dY/dt = f(t, Y)
 * Y = [x, y, z, vx, vy, vz]
 * powered: 1 αν ο κινητήρας λειτουργεί (0 <= t < tb), 0 αν έχει σβήσει (t >= tb)
 */

static void compute_derivates(double t, const double Y[6], const SimParams *p, int powered, double dY[6])
{
    double vx = Y[3];
    double vy = Y[4];
    double vz = Y[5];

    dY[0] = vx;
    dY[1] = vy;
    dY[2] = vz;

    double m, T;
    if(powered)
    {
        m = p->m0 - p->beta * t;
        T = p->T0;
    }
    else{
        m = p->m0 - p->beta * t;
        T = 0.0;
    }
    // Μετατροπή γωνιών σε ακτίνια
     double theta = p->theta_deg * (M_PI / 180.0);
     double phi = p->phi_deg * (M_PI / 180.0);

     //Συνιστώσες Ώθησης
     double Tx = T * cos(theta) * cos(phi);
     double Ty = T * cos(theta) * sin(phi);
     double Tz = T * sin(theta);

     //Σχετική Ταχύτητα Πυραύλου ως προς τον αέρα
     double vrel_x = vx - p->wx;
     double vrel_y = vy - p->wy;
     double vrel_z = vz - p->wz;

    double vrel_mag = sqrt(vrel_x * vrel_x + vrel_y * vrel_y + vrel_z * vrel_y);
    double drag_factor = -0.5 * p->rho * p->Cd * p->A * vrel_mag;
    double FD_x = drag_factor * vrel_x;
    double FD_y = drag_factor * vrel_y;
    double FD_z = drag_factor * vrel_z;
    
    //Παράγωγοι Ταχύτητας
    dY[3] = (Tx + FD_x) / m;
    dY[4] = (Ty + FD_y) / m;
    dY[5] = ((Tz + FD_z) / m) - p->g;
}

//Μέθοδος Euler
static void euler_method(double t, double dt,const double Y[6],const SimParams *p,int powered,double Y_next[6])
{
    double k1[6];
    compute_derivates(t,Y,p,powered,k1);
    for(int i = 0; i < 6 ; i++)
    {
        Y_next[i] = Y[i] + dt * k1[i];
    }
}

//Μέθοδος Runge-Kutta 4ης Τάξης
static void rk4_method(double t, double dt, const double Y[6], const SimParams *p, int powered, double Y_next[6])
{
    double k1[6],k2[6],k3[6],k4[6],Y_temp[6];

    //k1 = f(t, Y)
    compute_derivates(t,Y,p,powered,k1);

    //k2 = f(t + dt/2, Y + (dt/2)*k1)
    for (int i = 0; i < 6; i++)
    {
        Y_temp[i] = Y[i] + 0.5 * dt * k1[i];
    }
    compute_derivates(t,Y,p,powered,k2);

    // k3 = f(t + dt/2, Y + (dt/2)*k2)
    for (int i = 0; i < 6; i++)
    {
        Y_temp[i] = Y[i] + 0.5 * dt * k3[i];
    }
    compute_derivates(t,Y,p,powered,k3);

    // k4 = f(t + dt, Y + dt*k3)
    for(int i = 0; i < 6; i++)
    {
        Y_temp[i] = Y[i] + dt * k3[i];
    }
    compute_derivates(t,Y,p,powered,k4);

    // Συνδυασμός των 4 κλίσεων (Σταθμισμένος Μέσος Όρος)
    for (int i = 0; i < 6; i++) 
    {
        Y_next[i] = Y[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }

    /**
 * Κύρια συνάρτηση προσομοίωσης που καλείται από την Python (via ctypes).
 * Γεμίζει τους προ-δεσμευμένους πίνακες t_out, x_out, ..., vz_out (μέγιστου μεγέθους max_len)
 * και επιστρέφει τα συγκεντρωτικά αποτελέσματα στη δομή SimSummary.
 */

//EXPORT FlightMetrics run_simulation()

}

