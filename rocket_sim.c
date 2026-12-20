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