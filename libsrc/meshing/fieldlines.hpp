#ifndef FIELDLINES_HPP_INCLUDED
#define FIELDLINES_HPP_INCLUDED

namespace netgen
{

class RKStepper
{
private:
  Array<double> c,b;
  TABLE<double> *a;
  int steps;
  int order;

  double tolerance;

  Array<Vec<3>> K;

  int stepcount;

  double h;
  double startt;
  double startt_bak;
  Point<3> startval;
  Point<3> startval_bak;

  bool adaptive;
  int adrun;
  Point<3> valh;

  int notrestarted;

public:

  DLL_HEADER ~RKStepper();

  RKStepper(int type = 0);
  RKStepper(const RKStepper & other);

  void SetTolerance(const double tol){tolerance = tol;}

  void StartNextValCalc(const Point<3> & astartval, const double astartt, const double ah, const bool aadaptive = false);

  bool GetNextData(Point<3> & val, double & t, double & ah);

  bool FeedNextF(const Vec<3> & f);
};




class FieldLineCalc
{
private:
  const Mesh & mesh;

  typedef std::function<bool (int elnr, const double *, Vec<3> &)> VectorFunction;
  // also returns the value drawn on the line (default: the length of the vector)
  typedef std::function<bool (int elnr, const double *, Vec<3> &, double &)> VectorValueFunction;

  const VectorFunction & func;
  VectorValueFunction valuefunc;   // used instead of func when set

  // Line-field mode, for fields that have a direction but no orientation, such as eigenvector
  // fields (tendex and vortex lines): every vector is flipped to continue the direction of the
  // line, and a line ends where the function returns false (e.g. degenerate eigenvalues).
  bool line_field = false;
  RKStepper stepper;

  // remembered so that each thread can build its own stepper: RKStepper
  // carries the state of one integration and cannot be shared
  int rk_type;
  double tolerance;

  Array<double> values;
  Array<Point<3>> pstart, pend;

  double maxlength;

  int maxpoints;

  int direction;

  Point<3> pmin, pmax;
  double rad;

  double critical_value;

  bool randomized;

  double thickness;

public:
  DLL_HEADER FieldLineCalc(const Mesh & amesh, const VectorFunction & afunc,
                const double rel_length, const int amaxpoints = -1,
                const double rel_thickness = -1, const double rel_tolerance = -1, const int rk_type = 0, const int adirection = 0);

  DLL_HEADER ~FieldLineCalc();

  void SetCriticalValue(const double val) { critical_value = val; }

  void SetValueFunction(VectorValueFunction f) { valuefunc = std::move(f); }
  void SetLineField(bool b) { line_field = b; }

  void Randomized(void) { randomized = true; }
  void NotRandomized(void) { randomized = false; }

  DLL_HEADER void Calc(const Point<3> & startpoint, Array<Point<3>> & points, Array<double> & vals, Array<bool> & drawelems, Array<int> & dirstart);

  // re-entrant form: all mutable state (stepper, critical value) is passed
  // in, so field lines can be traced in parallel
  DLL_HEADER void Calc(const Point<3> & startpoint, Array<Point<3>> & points, Array<double> & vals,
                       Array<bool> & drawelems, Array<int> & dirstart,
                       RKStepper & stepper, double crit_value) const;

  DLL_HEADER void GenerateFieldLines(Array<Point<3>> & potential_startpoints, const int numlines);

  const auto & GetPStart() const { return pstart; }
  const auto & GetPEnd() const { return pend; }
  const auto & GetValues() const { return values; }
  const auto GetThickness() const { return thickness; }
};

} // namespace netgen

#endif // VSFIELDLINES_HPP_INCLUDED
