/* Header file for maths functions in ya_math_lib
 Written by Peter Miller, 1/9/2026
 
 Note if YA_MATH_LIB_REPLACE  is defined cr_xxx and ya_xxx routines will replace standard C functions (via #defines), making it easy to swap existing code to use these functions
 e.g use:
   #define YA_MATH_LIB_REPLACE  // specify we want to replace standard C functions MUST come before #include on line below to be effective
   #include "../ya_math_lib/ya_math.h" // for cc_xxx maths functions 
  
Version 1.1 
	adds "derived" functions ya_tan(), ya_asin(), ya_acos() which are not correctly rounded and have errors > 0.500ulp (very similar to the errors with the UCRT), but will give consistent results between different compilers/operating systems / processors
	ya_sin(),ya_cos(),ya_exp() and ya_log() functions added which use a hybrid of the algorithms in llvm maths functions and the CORE MATHS functions to give faster execution speed  (and less sensitivity to the use of the FMA instruction except in ll_exp) with identical accuracy

Version 1.2
	Updated to most recent core_maths release - this made the cr_xxx functions faster than the ya_xxx functions in all cases. 
 	
Version 2.0
  adds additional functions so full set of cr_xxx functions for C89/C90 provided.
   Added cr_asin(), cr_acos(),cr_atan(), cr_cosh(), cr_sinh(), cr_tanh(), cr_log10(), cr_tan()
   ya_pow() function - significant speed ups for x^0, x^1, x^2,  x^0.5 (these were already special cases in the code, but the test for them has now been moved earlier in the code to avoid unnecessary calculations) and x^-1
 
  These functions optionally support errno - this can be configured in ya_crmath_config.h (by default they are configured not to use errno)
  
Timings - with fma enabled (-mfma), gcc 16.2.0 - timing given as a multiplier where 1.00 means the same speed, 2.00 means took twice as long as standard compiler implementation (which is not correctly rounded)
=================================
Function 	 1v1-m64	1v2-m64 2v0-m32	2v0-m64			comments
 cr_sqrt		1.00		1.00		1.00				1.00				(using __builtin_sqrt(x) )
 cr_sqrt		4.02		4.11	  11.43				4.11				(using C implementation in cr_sqrt.c )
 cr_log			1.30		1.16		1.11				1.19
 cr_log10		n/a		n/a		1.09				1.46
 cr_exp			1.21		1.20		1.40				1.22
 cr_sin			3.45		1.40 	0.87				1.44				
 cr_cos			3.27		1.50		0.90				1.46				
 cr_atan2		1.20		1.23		0.60				1.19
 cr_atan		n/a		n/a		1.24				1.92
 cr_cosh		n/a		n/a		0.25				0.79
 cr_sinh		n/a		n/a		0.31				0.85
 cr_tanh		n/a		n/a		0.36				0.91
 cr_pow	    n/a	  18.75		7.80				3.59		x^1 = x (compiler optimiser does this for baseline)
				    n/a	  19.71		6.58				3.81		x^2 = x*x (compiler optimiser does this for baseline)
					1.21		1.22		0.95				1.10		x^3
					1.37		1.37		0.32				0.24		x^0.5 =sqrt(x)
					n/a		n/a		8.18				4.26		x^-1 = 1/x (compiler optimiser does this for baseline)
					1.19		1.21		0.82				1.18		x^-0.5 = 1/sqrt(x)
					n/a		1.08		0.96				1.09		x^(2/3) = x^0.66666666666666662966	
cr_tan			n/a		n/a		2.16				2.65
cr_asin			n/a		n/a		0.70				1.49				
cr_acos		n/a		n/a		0.91				1.62

 
 Numerical Recipes says "If your programs runtime is dominated by evaluating trigonometric functions you are probably doing something wrong"!
 It then offers the following recurrence to step sin/cos by a constant increment d from the previous value x (if initial x=0, sin(0)=0 and cos(0)=1)
 
	 cos(x+d)=cos(x)-(a*cos(x)+b*sin(x))
	 sin(x+d)=sin(x)-(a*sin(x)-b*cos(x))
 
 where a and b are precomputed as:
	 a=2*(sin(d/2))^2
	 b=sin(d)
 => Numerical Recipes says the reason for this implementation is that a & b do not lose significance if the increment d is small.
 
 
with gcc  :
	 -msse4.2
	-mfpmath=sse
	-mfma
	-mavx2    (this is not essential, but if fma is present then avx2 is also present so we might as well let the compiler use it! )
	-O3
	-fno-math-errno
	-DNDEBUG
	
with C++ Builder 13 CE 64-bit Modern (Clang 20) project options:
	C++ Compiler - General compilation
		Instruction set : AVX2   (sets -target-feature +avx2)
	Advanced - floating point
		require maths functions to indicate errors : false
	Advanced - Other options
		Additional options to pass to the compiler : -ffp-contract=fast -target-feature +fma
	Optimizations
		Generate most optimised code (-O3) : true
		
*/
/*
This is licensed under the following standard MIT license:

----------------------------------------------------------------------
Copyright © 2026 Peter Miller.

Permission is hereby granted, free of charge, to any person obtaining
a copy of this software and associated documentation files (the
"Software"), to deal in the Software without restriction, including
without limitation the rights to use, copy, modify, merge, publish,
distribute, sublicense, and/or sell copies of the Software, and to
permit persons to whom the Software is furnished to do so, subject to
the following conditions:

The above copyright notice and this permission notice shall be
included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
----------------------------------------------------------------------
*/ 
#ifndef _ya_math_lib_h
#define _ya_math_lib_h

 #ifdef __cplusplus
 extern "C" {
 #endif 
	double cr_atan2(double y0, double x0);
	double cr_cos(double x);
	double cr_exp(double x);
	double cr_log(double x);
	double cr_pow(double x, double y);
	double cr_sin(double x);
	double cr_tan(double x);
	double cr_asin(double x);
	double cr_acos(double x);
	double cr_atan(double x);
	double cr_sinh(double x);
	double cr_cosh(double x);
	double cr_tanh(double x);
	double cr_log10(double x);
#if defined(__has_builtin) && __has_builtin(__builtin_sqrt)  && defined(__SSE2__) /*  is builtin for gcc and clang - we also need at least SSE2 as that introduced the SQRTSD instruction that gives an accurate sqrt of a double */
 #define cr_sqrt(x) __builtin_sqrt(x) /* https://members.loria.fr/PZimmermann/papers/accuracy.pdf says built in functions on gcc and clang are accurate to 0.500 ulp and are correctly rounded [ and they are significantly faster than C code in cr_sqrt.c as they typically compile to 1 assembly instruction ] */
 // note that for gcc -fno-math-errno  also gives a significant speedup where errno is not needed.
 // These functions optionally support errno - this can be configured in ya_crmath_config.h
#else /* using C code */	
	double cr_sqrt(double x);	
#endif	

// functions based on llvm algorithms (actually they are a hybrid of the llvm algorithms and the cr_xxx algorithms above)
// These are also accurate to 0.500ulp, but at 1v2 are slower  than the corresponding cr_xxx functions above in the test program with an i3-10100 and winlibs gcc 16.2.0 -m64 -mfma 
// According to "accuracy.pdf", the llvm atan2() and power() functions have an error >0.500 ulp so were not considered for use here
  double ya_sin(double x);
  double ya_cos(double x);
  double ya_log(double x);
  double ya_exp(double x);
 
// "derived" functions 
// tan=sin/cos by definition 
// max error found by test program is 1.21 ulp
// according to the paper "accuracy.pdf", the UCRT's tan(x)  is 1.32ulp
inline static double ya_tan(double x)
{
 return cr_sin(x)/cr_cos(x); // use cr_sin/cos as (at 1v2) they are significantly faster than ya_sin/cos
}

 // asin(x) = atan2 (x, sqrt ((1.0 + x) * (1.0 - x)))
 // (1+x)*(1-x) is more accurate than 1-x*x.
 // fma(x,-x,1.0) is slightly more accurate, but a little slower when fma is a single instruction, and quite a lot slower if fma is a function.
 // note asin(x) only valid for -1<=x<=1
// max error found by test program without fma is 1.10 ulp
// max error found by test program with fma is 0.87 ulp
// according to the paper "accuracy.pdf", the UCRT's asin(x)  is 0.960ulp
inline static double ya_asin(double x)
{
 //return cr_atan2(x,cr_sqrt((1.0 + x) * (1.0 - x)));
 return cr_atan2(x,cr_sqrt(__builtin_fma(x,-x,1.0)) );
}

 // acos(x) = atan2 (sqrt ((1.0 + x) * (1.0 - x)), x)
 // (1+x)*(1-x) is more accurate than 1-x*x.
 // fma(x,-x,1.0) is slightly more accurate, but a little slower when fma is a single instruction, and quite a lot slower if fma is a function.
 // note acos(x) only valid for -1<=x<=1
 // max error found by test program without fma is 1.31 ulp
 // max error found by test program with fma is 1.20  ulp
 // according to the paper "accuracy.pdf", the UCRT's acos(x)  is 0.932ulp
inline static double ya_acos(double x)
{
 //return cr_atan2(cr_sqrt((1.0 + x) * (1.0 - x)),x);
 return cr_atan2(cr_sqrt(__builtin_fma(x,-x,1.0)),x);
}
 
 #ifdef YA_CRMATH_LIB_REPLACE  /* if defined cr_xxx,ll_xxx and/or ya_xxx routines will replace standard C functions */
  #if 0 /* 1 means use the ya_xxx functions instead of cr_xxx functions , at 1v2 and with gcc 16.2.0, these are slower than the cr_xxx functions while giving exactly the same values */
  #define sin(x) ya_sin(x)
  #define cos(x) ya_cos(x)
  #define log(x) ya_log(x)
  #define exp(x) ya_exp(x)
#else /* use cr_xxx functions, faster, but should give identical results */
  #define sin(x) cr_sin(x)	
  #define cos(x) cr_cos(x)
  #define log(x) cr_log(x)  
  #define exp(x) cr_exp(x)  
#endif  
  #define atan2(y,x) cr_atan2((y),(x))
  #define pow(x,y) cr_pow((x),(y))
  #define  sqrt(x) cr_sqrt(x)
 #if 1 /* 2v0 functions all correctly rounded */
 	#define tan(x) cr_tan( x);
	#define asin(x) cr_asin( x);
	#define acos(x) cr_acos( x);
	#define atan(x) cr_atan( x);
	#define sinh(x) cr_sinh( x);
	#define cosh(x) cr_cosh( x);
	#define tanh(x) cr_tanh( x);
	#define log10(x) cr_log10( x);
#else /* these are the functions available in 1v2 */
  // note the next few functions give an error that is worse than 0.500 ulp, (see above but <=1.31ulp so still very small and almost identical to the <=1.32 with the UCRT)  but their results are repeatable
  #define tan(x) ya_tan(x)
  #define asin(x) ya_asin(x)
  #define acos(x) ya_acos(x)
 #endif
 #endif
 
 #ifdef __cplusplus
    }
 #endif

#endif // ifndef _ya_math_lib_h