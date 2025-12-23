#if !defined(__integrator_h)
#define __integrator_h

/* 
  Integrator of 1. order ODE defined as 
  
    dx/dt = F(t, x)     x in T^d
  
  using an adaptive step in a combination with some explicit EMBEDDED method of 
  some order. The embedded give also an approximation of the error at each step.

  Author: Martin Horvat, jan 2008
*/

/* General solver class:
  T  - numerical type for time
  F  - numerical tyep for states
  Derivative  - derivative in ODE (right side of the equation)
  Method  - explicit method of integration with given order
*/


template <class T, class F, class Method>
class TODEsolver {

  int dim;    // dimension of phase space

  
  Method *method;  // pointer to a method
  
  F *s, *ds;     // states needed in the steping
  
  public:
    
  TODEsolver(int dim) : dim(dim) {  
    method = new Method(dim);
    s = new F [dim];
    ds = new F [dim];
  }


  ~TODEsolver (){
    delete method;
    delete [] s;
    delete [] ds;
  }
  
  /*
    Integrator of the ODE dx/dt = F(x). Making a controled step over the 
    length dt with suggested integration step h

    input:
      eps -- relative precision on an interval of output assuming that 
             the error is gaussian distributed around zero
      dt -- time step
      h -- suggested integration step
      t -- current time at which input state is given
      state -- position of the ODE at time t

    output:  
      h -- last integration step
      t -- new time, t+dt
      state -- poistion of the ODE at t+dt
      
    return:
      number of steps done to integrate between [t,t+dt]
  */

  int step(const T &eps, const T &dt, T & h, T & t, F *state, 
           bool normalize=true);
};

#define TINY 1e-15
#define SUPERTINY 1e-17
#define PERIOD_OF_CHECKING  5
#define PERIOD_OF_NOTCHECKING 20

#define DEBUG

template <class T, class F, class Method> 
int TODEsolver <T, F, Method>::step(const T &eps, const T &dt,  
                                    T & h, T & t, F *state, 
                                    bool normalize) {

  int i, checked = 0, not_checked = 0, steps = 0;
  
  bool check = true;
  
  T err, h_out = h, t_end = t + dt;
  
  if (h <= 0) 
    h_out = h = dt/10; 
  else if (t + h > t_end) 
    h = t_end - t;  

  memcpy(s, state, sizeof(F)*dim);
  
  do {
    
    method->step(h, t, s, ds);
    
    if (check) {

      err = 0;
      
      if (normalize)
        for (i = 0; i < dim; ++i)
          err = std::max(err, std::abs(ds[i])/std::max(1.0,std::abs(s[i])));
      else
        for (i = 0; i < dim; ++i)
          err = std::max(err, std::abs(ds[i]));
      
      #if defined(DEBUG)   
      std::cerr << t << '\t' << h << '\t' << err << '\t' << checked << '\n';   
      #endif 

      if (err > eps) {
        h_out = (h *= 0.9*exp(log(eps/err)/(method->order + 1)));
        memcpy(s, state, sizeof(F)*dim);
        checked = 0;
      } else {
        t += h;
        memcpy(state, s, sizeof(F)*dim);
        
        if (std::abs(t - t_end) < TINY) break;
        
        // is the step is to small but larger then zero      
        if (SUPERTINY < err && 10*err < eps) {
          h_out =(h *= 0.9*exp(log(eps/err)/(method->order+1)));
          checked = 0;
        } else if (++checked > PERIOD_OF_CHECKING) {
          check = false;
          not_checked = 0;
        }
        
        if (t + h > t_end) h = t_end - t; 
      } 
        
    } else {
      t += h;
      memcpy(state, s, sizeof(F)*dim);
      
      #if defined(DEBUG) 
      std::cerr << t << '\t' << '\n';
      #endif 

      if (std::abs(t - t_end) < TINY) break;
      
      if (++not_checked > PERIOD_OF_NOTCHECKING) {
        check = true;
        checked = 0;
      }
      
      if (t + h > t_end) h = t_end - t; 
    }
           
    ++steps;
  } while (true);

  h = h_out;
  return steps;
}		        
#undef TINY
#undef SUPERTINY
#undef PERIOD_OF_CHECKING
#undef PERIOD_OF_NOTCHECKING

/*
   Runge-Kutta-Merson method of 4th order
   
   Ref: Bohte Z  Numericne metode  (DMFA, 1991)
*/

template <class T, class F, class Derivative>
class RKM4 {

  int dim;
  
  public:
    
  F **k, *state_;
   
  static int order;
   
  RKM4 (int dim):dim(dim){
    k = new F* [5];
    for (int i = 0; i < 5; ++i) k[i] = new F [dim];
    state_ = new F [dim];
  }
  
  ~RKM4(){
    for (int i = 0; i < 5; ++i) delete [] k[i];
    delete [] state_;
    delete [] k;
  }
     
  void step(const T &h, const T &t, F *state, F *dstate = 0){

    int i; 

    Derivative()(t, state, k[0]);
    
    for (i = 0; i < dim; ++i)
      state_[i] = state[i] + (k[0][i] *= h)/3;
    
    Derivative()(t + h/3, state_, k[1]);   

    for (i = 0; i < dim; ++i)
      state_[i] = state[i] + ((k[1][i] *= h) + k[0][i])/6;

    Derivative()(t + h/3, state_, k[2]);
      
    for (i = 0; i < dim; ++i)
      state_[i] = state[i] + (3*(k[2][i] *=h) + k[0][i])/8;

    Derivative()(t + h/3, state_, k[3]);

    for (i = 0; i < dim; ++i)
      state_[i] = state[i] + 2*(k[3][i] *= h) - 1.5*k[2][i] + 0.5*k[0][i];
    
    Derivative()(t + h, state_, k[4]);
    
    if (dstate)
      for (i = 0; i < dim; ++i) {
        state[i] += (k[0][i] + 4*k[3][i] + (k[4][i] *= h))/6.0;
        dstate[i] = (2*k[0][i] - 9*k[2][i] + 8*k[3][i] - k[4][i])/30.0;
      }
    else
      for (i = 0; i < dim; ++i)
        state[i] += (k[0][i] + 4*k[3][i] + (k[4][i] *= h))/6.0;
      
  }
};

template <class T, class F, class Derivative>
int RKM4<T,F,Derivative>::order = 4;

/*
   Hairer method (p=8) 
  
  Ref: P.J. Price and J.R. Dormand
*/

template <class T, class F, class Derivative>
class Hairer8 {

  int dim;
  
  T **a, *b, *b_, *c;

  public:

  F **k, *state_;

  static int order;
    
  Hairer8 (int dim) : dim(dim) {
    int i, j;
        
    k = new F* [13];    
    for (i = 0; i < 13; ++i) 
      k[i] = new F [dim];
    
    state_ = new F [dim];
    
    a = new T* [12];
 
    for (i = 0; i < 12; ++i) {
      a[i] = new T [i+1];
      for (j = 0; j <= i; ++j) a[i][j] = 0.0;
    }
 
    // Original Prince-Dormand 8 (7), DOPRI 8 in Hairer I
    a[ 0][ 0] =  1.0/18.0;
    a[ 1][ 0] =  1.0/48.0;
    a[ 1][ 1] =  1.0/16.0;
    a[ 2][ 0] =  1.0/32.0;
    a[ 2][ 2] =  3.0/32.0;
    a[ 3][ 0] =  5.0/16.0;
    a[ 3][ 2] = -75.0/64.0;
    a[ 3][ 3] =  75.0/64.0;
    a[ 4][ 0] =  3.0/80.0;
    a[ 4][ 3] =  3.0/16.0;
    a[ 4][ 4] =  3.0/20.0;
    a[ 5][ 0] =  29443841.0/614563906.0;
    a[ 5][ 3] =  77736538.0/692538347.0;
    a[ 5][ 4] = -28693883.0/1125000000.0;
    a[ 5][ 5] =  23124283.0/1800000000.0;
    a[ 6][ 0] =  16016141.0/946692911.0;
    a[ 6][ 3] =  61564180.0/158732637.0;
    a[ 6][ 4] =  22789713.0/633445777.0;
    a[ 6][ 5] =  545815736.0/2771057229.0;
    a[ 6][ 6] = -180193667.0/1043307555.0;
    a[ 7][ 0] =  39632708.0/573591083.0;
    a[ 7][ 3] = -433636366.0/683701615.0;
    a[ 7][ 4] = -421739975.0/2616292301.0;
    a[ 7][ 5] =  100302831.0/723423059.0;
    a[ 7][ 6] =  790204164.0/839813087.0;
    a[ 7][ 7] =  800635310.0/3783071287.0;
    a[ 8][ 0] =  246121993.0/1340847787.0;
    a[ 8][ 3] = -37695042795.0/15268766246.0;
    a[ 8][ 4] = -309121744.0/1061227803.0;
    a[ 8][ 5] = -12992083.0/490766935.0;
    a[ 8][ 6] =  6005943493.0/2108947869.0;
    a[ 8][ 7] =  393006217.0/1396673457.0;
    a[ 8][ 8] =  123872331.0/1001029789.0;
    a[ 9][ 0] = -1028468189.0/846180014.0;
    a[ 9][ 3] =  8478235783.0/508512852.0;
    a[ 9][ 4] =  1311729495.0/1432422823.0;
    a[ 9][ 5] = -10304129995.0/1701304382.0;
    a[ 9][ 6] = -48777925059.0/3047939560.0;
    a[ 9][ 7] =  15336726248.0/1032824649.0;
    a[ 9][ 8] = -45442868181.0/3398467696.0;
    a[ 9][ 9] =  3065993473.0/597172653.0;
    a[10][ 0] =  185892177.0/718116043.0;
    a[10][ 3] = -3185094517.0/667107341.0;
    a[10][ 4] = -477755414.0/1098053517.0;
    a[10][ 5] = -703635378.0/230739211.0;
    a[10][ 6] =  5731566787.0/1027545527.0;
    a[10][ 7] =  5232866602.0/850066563.0;
    a[10][ 8] = -4093664535.0/808688257.0;
    a[10][ 9] =  3962137247.0/1805957418.0;
    a[10][10] =  65686358.0/487910083.0;
    a[11][ 0] =  403863854.0/491063109.0;
    a[11][ 3] = -5068492393.0/434740067.0;
    a[11][ 4] = -411421997.0/543043805.0;
    a[11][ 5] =  652783627.0/914296604.0;
    a[11][ 6] =  11173962825.0/925320556.0;
    a[11][ 7] = -13158990841.0/6184727034.0;
    a[11][ 8] =  3936647629.0/1978049680.0;
    a[11][ 9] = -160528059.0/685178525.0;
    a[11][10] =  248638103.0/1413531060.0;
   
    b = new T [13]; 
    memset(b,0, sizeof(T)*13);
    b[ 0] =  13451932.0/455176623.0;
    b[ 5] = -808719846.0/976000145.0;
    b[ 6] =  1757004468.0/5645159321.0;
    b[ 7] =  656045339.0/265891186.0;
    b[ 8] = -3867574721.0/1518517206.0;
    b[ 9] =  465885868.0/322736535.0;
    b[10] =  53011238.0/667516719.0;
    b[11] =  2.0/45.0;

    b_ = new T [13]; 
    memset(b_,0, sizeof(T)*13);
    b_[ 0] =  14005451/335480064.0 - b[0];
    b_[ 5] = -59238493/1068277825.0 -b[5];
    b_[ 6] = 181606767/758867731.0  - b[6];
    b_[ 7] = 561292985/797845732.0 - b[7];
    b_[ 8] = -1041891430/1371343529.0 - b[8];
    b_[ 9] = 760417239/1151165299.0 - b[9];
    b_[10] = 118820643/751138087.0 - b[10];
    b_[11] = -528747749/2220607170.0 - b[11];
    b_[12] = 1/4.0;
    

    c = new T [12];
    c[ 0] =  1.0/18.0;
    c[ 1] =  1.0/12.0;
    c[ 2] =  1.0/8.0;
    c[ 3] =  5.0/16.0;
    c[ 4] =  3.0/8.0;
    c[ 5] =  59.0/400.0;
    c[ 6] =  93.0/200.0;
    c[ 7] =  5490023248.0/9719169821.0;
    c[ 8] =  13.0/20.0;
    c[ 9] =  1201146811.0/1299019798.0;
    c[10] =  1.0;
    c[11] =  1.0;
  
  }
  
  ~Hairer8(){
    int i;

    delete [] b;
    delete [] b_;
    delete [] c;

    for (i = 0; i < 12; i++) delete [] a[i];
    delete [] a;

    delete [] state_;    
    
    for (i = 0; i < 13; i++) delete [] k[i];
    delete [] k;

  }
  
  void step(const T &h, const T &t, F *state, F *dstate = 0){

    int i, j, l;
    
    F tmp, tmp_;
    
    Derivative()(t, state, k[0]);
    
    for (i = 0; i < 12; ++i) {
      
      for (l = 0; l < dim; ++l) {
      
        tmp = 0;
        for (j = 0; j <= i; ++j) tmp += a[i][j]*k[j][l];
        
        state_[l] = state[l] + h*tmp;
      }
     
      Derivative()(t + c[i]*h, state_, k[i+1]);
    }
    
    if (dstate)
      for (l = 0; l < dim; ++l) {
        tmp = tmp_ = 0.0;
        
        for (i = 0; i < 13; i++) {
          tmp  += b[i]*k[i][l]; 
          tmp_ += b_[i]*k[i][l];
        }
        
        state[l] += h*tmp;
        dstate[l] = h*tmp_;
      }  
    else   
      for (l = 0; l < dim; ++l) {
        tmp = 0.0;
        
        for (i = 0; i < 13; i++) tmp  += b[i]*k[i][l]; 
        
        state[l] += h*tmp;
      }  
  }
};
template <class T, class F, class Derivative>
int Hairer8<T,F,Derivative>::order = 8;
#endif

