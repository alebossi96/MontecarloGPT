#ifndef MONTECARLO_HPP
#define MONTECARLO_HPP

#include <iostream>
#include <random>
#include <functional>
#include <cmath>
#include <fstream>
#include <cstdlib>
#include <opencv2/core.hpp>
#include <opencv2/imgproc.hpp>
#include <opencv2/highgui.hpp>

#define PI 3.14159265358979323846
#define C_LIGHT 29.9  //TODO speed of light cm/ns

#define CH_PER_UNIT int(1e3)
#define NUM_PHOTONS 10000000
#define SIZE_LIST_ANGLE 1000
#define TIME_LIMIT 1
#define PHOTON_INTEGRATION 100000
#define SIZE_IMG_X 700
#define SIZE_IMG_Y 700
// Structure to represent a 3D vector
class Vector 
    {
    public:
        Vector(const double &x,const double &y);
        Vector(const Vector &v);
        double x;
        double y;
        double operator *(const Vector &a);
        Vector operator *(const double &a);
        Vector operator +(const Vector &a);
        Vector& operator +=(const Vector &a);
        
        friend std::ostream& operator<<(std::ostream& os, const Vector& v);
    };
    

// Structure to represent a photon
class Photon
    {
    public:

        Vector position;
        Vector direction;
        double dl;
        Photon(const Vector &position_,const Vector &direction_, const double &mu_s_);
        double length, time;
        void propagatePhoton(std::mt19937& rng, double g);//propagate the photon
        void generateRandomDirection(std::mt19937& rng,double g);
    private:
        const double mu_s;
        void computeOutputVersor(const double &deflectionAngle, const double &azimuthAngleDeflection);
        // generate a random direction of scattering

    };
class Detector
    {
    public:
        Detector(const Vector &position, const double radius);
        bool is_recorded(const Photon &photon, const Vector &previous_position, int cont);
        Vector position;
    private:
        
        double radius;
    };
class Results
    {
    public:
        Results();
        std::array<int, int(TIME_LIMIT*CH_PER_UNIT)> tcspc;
        std::array<int, SIZE_LIST_ANGLE+1> cos_angle;
    };
// Function to generate a random number between 0 and 1 using a uniform distribution
int sign(const double &x);
void find_v1(Vector &v1, const Vector &v0, double theta, double phi);
double rand01(std::mt19937& rng);
// Calculate the CDF for the Henyey-Greenstein phase function
double henyey_greenstein_F(const double &theta, const double &g);
// fill array of angles of scattering
std::array<double, SIZE_LIST_ANGLE> inverse_transform_sampling(std::function<double( const double &, const double &)> cdf, const double &g);
std::vector<double> test_angle(const double &g, const int &num_sct);
std::vector<double> test_mus(const double &mu_s, const int &num_sct);
Results simulate(const double &g, const double &mu_s, Detector &detector);
void drawPhoton(cv::Mat& img, const Vector& position, const cv::Scalar& color);
#endif
