/* general settings (#defines) for ya_crmath_lib functions

  Created by Peter Miller, 11/9/2026
  This version Peter Miler 14/12/2026 
		- adds support for -Ofast and -m32 (32 bit 386 targets) to avoid having to add this to every file
		- adds 	roundeven_finite(x) so only 1 copy present										
*/
  #ifndef _ya_crmath_config_h
   #define _ya_crmath_config_h
 // #define CORE_MATH_SUPPORT_ERRNO /* if defined then support errno in core-maths functions - note cr_sqrt does not support this at present */
			// also note that supporting errno makes a significant difference to the compiled speed with sqty - so the use of the gcc arg -fmo-math-errno or #pragma GCC optimize ("O3,no-math-errno") is recommended unless errno is really required
// #define 	CORE_MATH_SUPPORT_INEXACT /* if defined then support inexact flag in the floating point environment - added Peter Miller 31/12/2026 as a lot of operations set inexact flag, but its normally ignored - only used in pow() where it needs quite complex code to support */ 		
  #define SQRT_FENV_SUPPORT 1 /*  For cr_sqrt() C function only : 1 means support to handle rounding modes and inexact exception, 0 means only basic rounding [ which is faster] */
 
#if   defined(CORE_MATH_SUPPORT_ERRNO) && !defined(CORE_MATH_SUPPORT_INEXACT)
 #define CORE_MATH_SUPPORT_INEXACT /* CORE_MATH_SUPPORT_ERRNO needs CORE_MATH_SUPPORT_INEXACT */
#endif

  /* Peter Miller: crmaths  code  cannot be compiled with -Ofast as this makes the compiler break some C rules that we need, so make sure of this here */
/* we also need -msse2 and -mfpmath=sse to actually use the sse instructions for float and double maths */
#if (__GNUC__ > 4 || (__GNUC__ == 4 && __GNUC_MINOR__ >= 7)) || defined(__clang__)
 #if !defined(__BORLANDC__)
  #pragma GCC push_options
  #pragma GCC optimize ("-O3") /* cannot use Ofast, normally -O3 is OK. Note macro expansion does not work here ! */
 #endif
 // based on  https://jdebp.uk/FGA/predefined-macros-processor.html "__i386__" is set by GCC,Clang,Intel which is good enough as the outer #if limits us to gcc and clang
 #ifdef __i386__
   #pragma GCC target("sse2,fpmath=sse") /* -msse2 and -mfpmath=sse */
 #endif 
#endif

/* __builtin_roundeven was introduced in gcc 10:
   https://gcc.gnu.org/gcc-10/changes.html,   and in clang 17 
 */
 /* Peter Miller moved here 14/12/2026 as previously was in pow.h and exp.c , this way there is only 1 copy to keep up to date */
  
 #if defined(__has_builtin) && __has_builtin(__builtin_roundeven) /*  Peter Miler 14/12/2026 as more robust than original code which gave linker errors with winlibs gcc , also added "#pragma message" to tell user what was used */
  # define roundeven_finite(x) __builtin_roundeven (x)
  #ifndef NDEBUG
   #pragma message( "roundeven_finite() using __builtin_roundeven")
  #endif
#else
/* round x to nearest integer, breaking ties to even */
 #ifndef NDEBUG
  #pragma message( "roundeven_finite(x) using C function")
 #endif
static double
roundeven_finite (double x)
{
  double ix;
# if (defined(__GNUC__) || defined(__clang__)) && (defined(__AVX__) || defined(__SSE4_1__) || (__ARM_ARCH >= 8))
#  if defined __AVX__
   __asm__("vroundsd $0x8,%1,%1,%0":"=x"(ix):"x"(x));
#  elif __ARM_ARCH >= 8
   __asm__ ("frintn %d0, %d1":"=w"(ix):"w"(x));
#  else /* __SSE4_1__ */
   __asm__("roundsd $0x8,%1,%0":"=x"(ix):"x"(x));
#  endif
# else
  ix = __builtin_round (x); /* nearest, away from 0 */
  if (__builtin_fabs (ix - x) == 0.5)
  {
    /* if ix is odd, we should return ix-1 if x>0, and ix+1 if x<0 */
    union { double f; uint64_t n; } u, v;
    u.f = ix;
    v.f = ix - __builtin_copysign (1.0, x);
   /* Warning: v.n is 0 when x=0.5; while u.n cannot be zero since ix
       is rounded away from zero. */
    if (v.n == 0 || __builtin_ctzll (v.n) > __builtin_ctzll (u.n))	
      ix = v.f;
  }
# endif
  return ix;
}
#endif /* defined(__has_builtin) */
#endif /* _ya_crmath_config_h */