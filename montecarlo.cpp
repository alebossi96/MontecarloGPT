#include "montecarlo.hpp"

int sign(const double &x)
    {
    if(x>0)
        return 1;
    return -1;
    }
Vector::Vector(const double &x,const double &y)
    {
    this->x = x;
    this->y = y;
    }
Vector::Vector(const Vector &v)
    {
    this->x = v.x;
    this->y = v.y;
    }
Vector Vector::operator *(const double &a)
    {
    Vector v(a*this->x, a*this->y);
    return v;
    }
double Vector::operator *(const Vector &a)
    {
    return a.x*this->x + a.y*this->y;
    }
Vector Vector::operator +(const Vector &a)
    {
    Vector v(a.x+this->x, a.y+this->y);
    return v;
    }
Vector& Vector::operator +=(const Vector &a)
    {
    this->x += a.x;
    this->y += a.y;
    return *this;
    }

std::ostream& operator<<(std::ostream& os, const Vector& v)
    {
    os <<v.x<<" "<<v.y;
    return os;
    }

Photon::Photon(const Vector &position_,const Vector &direction_, const double &mu_s_):
    position(position_),
    direction(direction_),
    mu_s(mu_s_)
    {
    
    length = 0;
    time = 0;
    }
Detector::Detector(const Vector &position_, const double radius_):
    position(position_),
    radius{radius_}{}
Results::Results()
    {
    for(std::size_t i = 0; i<this->tcspc.size(); ++i)
        this->tcspc[i] = 0;
    
    for(std::size_t i = 0; i<this->cos_angle.size(); ++i)
        this->cos_angle[i] = 0;
    for(std::size_t i = 0; i<this->dl.size(); ++i)
        this->dl[i] = 0;
    }
bool Detector::is_recorded(const Photon &photon, const Vector &previous_position, int cont)
    {
    
    if (previous_position.y < 0 && photon.position.y>0){
    
        double t =  -photon.position.y/photon.direction.y;
        double x_intersection = photon.direction.x*t+ photon.position.x;
        double x = x_intersection - this->position.x;
        //std::cout<<x_intersection << " "<<x_det<<" "<<y_intersection << " "<<y_det<<std::endl;
        if (x*x< this->radius*this->radius)
            {
            std::cout<<previous_position.y<<"  -- "<< cont<<std::endl;
            return true;
            }
        }
    return false;
    }
double rand01(std::mt19937& rng) 
    {// Function to generate a random number between 0 and 1 using a uniform distribution
    std::uniform_real_distribution<double> dist(0.0, 1.0);
    return dist(rng);
    }
void find_v1(Vector &v1, const Vector &v0, double cosTheta, double phi)
    {
    //double cosTheta = cos(theta);
    double sinTheta = sqrt(1.-cosTheta*cosTheta);

    v1.x = v0.x * cosTheta - v0.y * sinTheta;
    v1.y = v0.x * sinTheta + v0.y * cosTheta;
    }
void Photon::generateRandomDirection(std::mt19937& rng, double g)
    {// generate a random direction of scattering
    // Generate the scattering angle using the inverse CDF of the provided probability function
    double cos_theta;
    double y;
    if (g == 0)
        {
        cos_theta = 1- 2*rand01(rng);
        }
    else
        {
        y = rand01(rng);
        //double A = (g*g - 1)/(1+g-2*g*y);
        //cos_theta = (1+g*g)/(2*g) -A*A/(2*g);
        cos_theta = (1 + pow(g, 2)) / (2 * g) - pow((pow(g, 2) - 1) / (2 * g * y - g - 1), 2) / (2 * g);
        }
    //std::cout<<cos(theta)<<" ";
    double phi = 2 * PI * rand01(rng);
    Vector u(this->direction);
    this->theta = cos_theta;
    find_v1(this->direction, u, cos_theta, phi);
    //this->computeOutputVersor(theta, azimuth);
    }
void drawPhoton(cv::Mat& img, const Vector& position, const cv::Scalar& color) {
    int scale_x = 100;
    int scale_y = 100; 
    int x = static_cast<int>(-position.x*scale_x+SIZE_IMG_X/2);
    int y = static_cast<int>(-position.y*scale_y+SIZE_IMG_Y/2);
    cv::circle(img, cv::Point(x, y), 4, color, -2);
}
void drawDet(cv::Mat& img, const Vector& position, const cv::Scalar& color) {
    int scale_x = 100;
    int scale_y = 100; 
    int x = static_cast<int>(-position.x*scale_x+SIZE_IMG_X/2);
    int y = static_cast<int>(-position.y*scale_y+SIZE_IMG_Y/2);
    cv::circle(img, cv::Point(x, y), 40, color, -2);
}
void Photon::propagatePhoton(std::mt19937& rng, double g)
    {
    this->dl = -log(1-rand01(rng))/this->mu_s;
    //double dt = dl/C_LIGHT;
    this->length+=this->dl;
    generateRandomDirection(rng, g);
    this->position += this->direction*dl;    // Propagate the photon in new direction
    //std::cout<<this->position<<" "<< this->direction<<std::endl;
    
    }

Results simulate(const double &g, const double &mu_s, Detector &detector)
    {

    cv::Scalar color(0, 255, 0); // Green color for the photon

    // Create a random number generator
    std::mt19937 rng(12345);
    //int numScatteringEvents = 3;
    //std::vector<int> tcspc(TIME_LIMIT*CH_PER_UNIT);
    Results res;
    //std::vector<double> cos_angle_sct;
    int tot = 0;
    for( int j = 0; j<NUM_PHOTONS; ++j)
        {
        int cont = 0;
        /*cv::Mat img(SIZE_IMG_X, SIZE_IMG_Y, CV_8UC3, cv::Scalar(0, 0, 0)); // Create a 500x500 black image
        drawDet(img, detector.position, cv::Scalar(255,0,0));*/
        Vector position_start(0,0);
        Vector direction_start(0,-1);
        Photon photon(position_start, direction_start, mu_s);
        
        // Propagate the photon through the medium
        //drawPhoton(img, photon.position, color);
        //cv::imshow("Photon Movement", img);
        std::vector<std::array<double, 2>> z_t_position;
        while (photon.time < TIME_LIMIT) 
            {
            cont++;
            Vector position_previous(photon.position);// Store the current position in a temporary variable
            Vector direction_previous(photon.direction);
            photon.propagatePhoton(rng, g);
            Vector direction_new(photon.direction);
            double cos_angle = direction_previous*direction_new;
            ++res.cos_angle[int((cos_angle+1)*SIZE_LIST_ANGLE/2)];
            double d_el = SIZE_LIST_ANGLE/20.;
            ++res.dl[photon.dl*mu_s*d_el];
            std::array<double, 2> z_t;
            z_t[0] = photon.position.y;
            z_t[1] =  photon.time;
            z_t_position.emplace_back(z_t);
            //std::cout<<photon.dl<< "  "<< photon.dl*mu_s<< "  "<< d_el<< photon.dl*mu_s*d_el<<std::endl;
            
            /*drawPhoton(img, photon.position, color);
            cv::imshow("Photon Movement", img);
            cv::waitKey(1); // Add a small delay between frames (30 ms)
            drawPhoton(img, Vector(0,0), cv::Scalar(255,255,255));*/
            
            if (detector.is_recorded(photon, position_previous, cont))
                {
                
                std::cout<<double(tot)/PHOTON_INTEGRATION<<std::endl;
                cv::waitKey(10);
                double time = photon.time- position_previous.y/photon.direction.y;
                 if(int(time*CH_PER_UNIT)>TIME_LIMIT*CH_PER_UNIT) break;
                
                ++res.tcspc[int(time*CH_PER_UNIT)];
                ++tot;
                res.photons_z_t_position.emplace_back(z_t_position);
                if(tot > PHOTON_INTEGRATION){
                    std::cout<<"tot:"<<tot<<std::endl;
                    //cv::waitKey(0); // Wait for a key press before closing the window
                    return res;                    
                    } 
                break;
                }
             photon.time = photon.length/C_LIGHT;  
            }
        }
        
    //exit:
    /*
    std::ofstream out_file("cos_ang.txt");
    if (!out_file) 
        {
        std::cerr << "Error opening file" << std::endl;
        return tcspc;
        }
    for(std::size_t i = 0; i<cos_angle_sct.size(); ++i)
        {
        out_file<<cos_angle_sct[i]<<std::endl;
        }
    out_file.close();
    
    for(std::size_t i = 0; i<res.cos_angle.size(); ++i)
        std::cout<<res.cos_angle[i]<<std::endl;
        */
    /*std::cout<<"tot:"<<tot<<std::endl;
    //cv::waitKey(0); // Wait for a key press before closing the window
    return res;*/
    }
