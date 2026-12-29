#define main checkerEntry
#include "../a/residual.cpp"
#undef main
int main(int argc, char **argv) {
  if (argc != 2)
    return 2;
  string test = argv[1];
  if (test == "axis")
    validateFlux(true, 1, 0);
  if (test == "flux")
    validateFlux(false, 135, 134);
  if (test == "node")
    symmetry({{1, 2, 3, 4}}, {{1, 2, 4, 4}});
  if (test == "trace") {
    Cell a{}, b{};
    Side c{};
    n = 8;
    ct = 10290737930;
    a.q = 3;
    b.q = 2;
    b.v[0][1] = 1;
    joinFace(a, b, 2, c);
  }
  if (test == "overflow")
    sq<48>(I(1) << 110);
  return 0;
}
