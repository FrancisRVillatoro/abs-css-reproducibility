// Independent environment self-test, not the manuscript verifier.
// Build:
// g++ -std=c++17 -O2 -frounding-math -ffp-contract=off -fno-fast-math 
//     fenv_binary64_test.cpp -o fenv_binary64_test
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#if defined(__SSE__)
#include <xmmintrin.h>
#endif

#pragma STDC FENV_ACCESS ON

static unsigned checked=0, failed=0;
static std::uint64_t bits(double x) {
  std::uint64_t u;
  std::memcpy(&u,&x,sizeof u);
  return u;
}
static void check(const char* label, double got, std::uint64_t expected) {
  ++checked;
  if (bits(got)!=expected) {
    ++failed;
    std::cout << "FAIL " << label << " got=0x" << std::hex << bits(got)
              << " expected=0x" << expected << std::dec << '\n';
  }
}
static bool round_to(int mode) {
  if (std::fesetround(mode)!=0 || std::fegetround()!=mode) {
    std::cout << "FAIL set rounding mode " << mode << '\n';
    ++failed;
    return false;
  }
  return true;
}

// Volatile arguments and noinline prevent constant folding and cross-call
// algebraic rearrangement; the implementation under test remains binary64.
__attribute__((noinline)) static double add(double x,double y) {
  volatile double a=x,b=y;
  return a+b;
}
__attribute__((noinline)) static double mul(double x,double y) {
  volatile double a=x,b=y;
  return a*b;
}
__attribute__((noinline)) static double divi(double x,double y) {
  volatile double a=x,b=y;
  return a/b;
}
__attribute__((noinline)) static double uncontracted(double x,double y,double z) {
  volatile double a=x,b=y,c=z;
  return a*b+c;
}
__attribute__((noinline)) static double upper_add_dual(double x,double y) {
  return -add(-x,-y);
}
__attribute__((noinline)) static double upper_mul_dual(double x,double y) {
  return -mul(-x,y);
}
__attribute__((noinline)) static double upper_div_dual(double x,double y) {
  return -divi(-x,y);
}

int main() {
  const int original_round=std::fegetround();
  std::cout << "compiler=" << __VERSION__ << '\n';
  std::cout << "sizeof(double)=" << sizeof(double)
            << " digits=" << std::numeric_limits<double>::digits
            << " radix=" << std::numeric_limits<double>::radix
            << " max_exponent=" << std::numeric_limits<double>::max_exponent
            << " IEC559=" << std::numeric_limits<double>::is_iec559
            << " FLT_EVAL_METHOD=" << FLT_EVAL_METHOD << '\n';
  if (sizeof(double)!=8 || std::numeric_limits<double>::digits!=53 ||
      std::numeric_limits<double>::radix!=2 ||
      std::numeric_limits<double>::max_exponent!=1024 ||
      !std::numeric_limits<double>::is_iec559 || FLT_EVAL_METHOD!=0) {
    std::cout << "FAIL binary64 format or evaluation model\n";
    ++failed;
  }
#if defined(__SSE__)
  const unsigned mxcsr=_mm_getcsr();
  std::cout << "MXCSR=0x" << std::hex << mxcsr << std::dec
            << " FTZ=" << ((mxcsr>>15)&1U)
            << " DAZ=" << ((mxcsr>>6)&1U) << '\n';
  if (mxcsr&((1U<<15)|(1U<<6))) {
    std::cout << "FAIL gradual-underflow mode\n";
    ++failed;
  }
#endif

  const double tiny=0x1p-1074;
  const double above_one=0x1.0000000000001p+0;
  const double below_one=0x1.ffffffffffffep-1; // 1-2^-52, exactly
  round_to(FE_DOWNWARD);
  check("down addition",add(1.0,0x1p-54),0x3ff0000000000000ULL);
  check("down negative addition",add(-1.0,-0x1p-54),0xbff0000000000001ULL);
  check("down multiplication",mul(above_one,above_one),0x3ff0000000000002ULL);
  check("down division 1/10",divi(1.0,10.0),0x3fb9999999999999ULL);
  check("down positive half subnormal",mul(tiny,0.5),0x0000000000000000ULL);
  check("down negative half subnormal",mul(-tiny,0.5),0x8000000000000001ULL);
  check("down gradual subnormal product",mul(tiny,1.5),0x0000000000000001ULL);
  check("exact subnormal addition",add(tiny,tiny),0x0000000000000002ULL);
  check("no fused contraction",uncontracted(above_one,below_one,-1.0),0xbca0000000000000ULL);

  check("dual up addition",upper_add_dual(1.0,0x1p-54),0x3ff0000000000001ULL);
  check("dual up negative addition",upper_add_dual(-1.0,-0x1p-54),0xbff0000000000000ULL);
  check("dual up multiplication",upper_mul_dual(above_one,above_one),0x3ff0000000000003ULL);
  check("dual up division",upper_div_dual(1.0,10.0),0x3fb999999999999aULL);
  check("dual up half subnormal",upper_mul_dual(tiny,0.5),0x0000000000000001ULL);
  check("dual up negative half subnormal",upper_mul_dual(-tiny,0.5),0x8000000000000000ULL);
  check("dual up subnormal product",upper_mul_dual(tiny,1.5),0x0000000000000002ULL);

  round_to(FE_UPWARD);
  check("native up addition",add(1.0,0x1p-54),0x3ff0000000000001ULL);
  check("native up negative addition",add(-1.0,-0x1p-54),0xbff0000000000000ULL);
  check("native up multiplication",mul(above_one,above_one),0x3ff0000000000003ULL);
  check("native up division",divi(1.0,10.0),0x3fb999999999999aULL);
  check("native up half subnormal",mul(tiny,0.5),0x0000000000000001ULL);
  check("native up negative half subnormal",mul(-tiny,0.5),0x8000000000000000ULL);
  check("native up subnormal product",mul(tiny,1.5),0x0000000000000002ULL);

  std::fesetround(original_round);
  std::cout << "checked=" << checked << " failed=" << failed << '\n';
  std::cout << (failed ? "FAIL" : "PASS") << '\n';
  return failed ? 1 : 0;
}
