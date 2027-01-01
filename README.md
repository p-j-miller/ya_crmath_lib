# ya_crmath_lib
ya_crmath_lib is a portable C maths library that should always give the same results independent of the C compiler / processor / operating system.
Functions are named cr_* which is a syntax proposed for a future C standard, "cr_" standing for "correct rounding".
Note this library contains a small subset of all the C maths functions - just enough for wmawk2.c initially (sin, cos, atan2, exp, log, sqrt, pow).

2v0 adds asin, acos, atan, cosh, sinh, tanh, log10, tan functions giving the full set for C89/C90. 
It also significantly speeds up the pow function for a number of special cases ( x^0, x^1, x^2,  x^0.5, x^-1).

It was created as the wmawk2 test program showed up differences between the windows 32 and 64 bit executables with sin() giving slightly different results.
According to https://blog.r-project.org/2026/01/06/debugging-sensitivity-to-c-math-library-and-mingw-w64-v12/  
	“The change in mingw-w64 v12 switched about 90 math functions from internal implementations to UCRT,
	 the Windows C runtime provided by Microsoft and shipped with the OS.
	 The goal of the change was improving performance and reducing maintenance cost of mingw-w64.”
 It also says “One should keep in mind, as reported in one of the earlier posts, that UCRT results are OS-specific, they differ between Windows versions.”.  
There is more detail in https://blog.r-project.org/2025/04/24/sensitivity-to-c-math-library-and-mingw-w64-v12/  and https://members.loria.fr/PZimmermann/papers/accuracy.pdf 

The last reference (accuracy.pdf) says  "The square root function seems to be correctly rounded for all (tested) libraries, as required by IEEE 754",
I selected the sqrt function from MUSL-1.2.6 library (one of the ones tested in "accuracy.pdf") as it does its internal calculations using integer maths, rather than floating point maths which many of the others I looked at did,
on the basis that cpu's tend to be faster on integer code.  For example the sqrt function in crlibm (see e.g.  https://github.com/taschini/crlibm/blob/master/docs/latex/sqrt.tex ) uses triple-double floating point maths for its final iteration.
The sqrt function at https://gitlab.com/gtd-gmbh/libmcs/-/blob/core-math/libm/mathd/sqrtd.c?ref_type=heads  (the SUN Microsystems implementation) also uses integer maths, but
 it generates the sqrt one bit at a time rather than MUSL which uses an iterative approach with a quadratic convergence rate (from an initial reasonably good estimate).

"accuracy.pdf" also provides the definition of "ulp" that is used here as a measure of accuracy, with 0.500 ulp meaning the results are as accurate as possible and larger values meaning lower accuracy.

cr_sqrt.c is from musl-1.2.6  - which is MIT licensed see below.
From 1v1 cr_sqrt() is implemented as a single assembler instruction for processors that support this (SSE2 and above).

Other cr_xxx functions are from the CORE-MATH project ( https://core-math.gitlabpages.inria.fr/ ) which is also under the MIT license.

The CORE-MATH projects mission is to provide on-the-shelf high performance open-source mathematical functions with correct rounding that can be integrated into current mathematical libraries.
This library does not provide a binary64 sqrt function, but does provide sin,cos,atan2,exp,log, pow.
Note that I actually used the code from core-math-binary64, a cross-platform library with binary64 methods from CORE-MATH designed by Bob Burger at https://github.com/indigobio/core-math-binary64 .
This says "The implementation is a snapshot of the src/binary64 directory of the CORE-MATH project, with the build and testing infrastructure removed. The function sources are otherwise unchanged."

The author of this library (ya_crmath_lib, Peter Miller) added some portability improvements to these functions (in particular for Intel-32 bit targets), and for the sqrt function provided a significant speedup for compilers that provide 128 bit integer variables. For 2v0 the author also revised cr_pow.c to give significantly faster results for a number of special cases ( x^0, x^1, x^2,  x^0.5, x^-1). The ya_xxx functions were created by the author, with ya_sin_cos.c, ya_log.c, ya_exp.c being based on the algorithms in llvm libc.
He also provided the test code.
 
Overall its believed these functions will operate correctly on any processor/C compiler which implements IEEE 754 format double precision floating point (binary64).

The ya_xxx functions available in 1v1 and 1v2 are still present, but the matching cr_xxx function is faster and at least as accurate.

## Timing

Timings - with fma enabled (-mfma), Winlibs gcc 16.2.0 -m64 using UCRT. The execution speed is given as a multiplier where 1.00 means the same speed, 2.00 means took twice as long as standard compiler implementation (which is not correctly rounded). Therefore numbers <1 mean the cr_xx functions are faster, while >1 mean they are slower.
Note for some of the pow() tests the compiler optimised the call to the function away when using the standard compiler implementation - this impacts ^1 (=x), ^2 (=x*x),
^-1 (=1/x).

|Function	| 1v1 | 1v2 | 2v0 |
|-----------|-----|-----|-----|
|cr_sqrt	| 1.00|	1.00| 1.00|	
|cr_log		| 1.30|	1.16| 1.19|
|cr_log10	| n/a |	n/a | 1.46|
|cr_exp		| 1.21|	1.20| 1.22|
|cr_sin		| 3.45|	1.40| 1.44|				
|cr_cos		| 3.27|	1.50| 1.46|				
|cr_atan2	| 1.20|	1.23| 1.19|
|cr_atan	| n/a |	n/a	| 1.92|
|cr_cosh	| n/a |	n/a	| 0.79|
|cr_sinh	| n/a |	n/a	| 0.85|
|cr_tanh	| n/a |	n/a	| 0.91|
|cr_pow ^1	| n/a |18.75| 3.59|		
|cr_pow ^2	| n/a |19.71| 3.81|		
|cr_pow ^3  | 1.21|	1.22| 1.10|		
|cr_pow ^0.5| 1.37|	1.37| 0.24|		
|cr_pow ^-1	| n/a |	n/a	| 4.26|		
|cr_pow^-0.5| 1.19|	1.21| 1.18|		
|cr_pow ^2/3| n/a |	1.08| 1.09|		
|cr_tan		| n/a |	n/a	| 2.65|
|cr_asin	| n/a |	n/a | 1.49|				
|cr_acos	| n/a |	n/a	| 1.62|

n/a means data not available (in most cases because the function did not exist at that revision).

These values are a little different different on Linux, and also depend on the gcc version.

More information on timing is given in ya_crmath.h

USE
===
At the start of files using these functions add (you may need to edit the relative path depending on your layout of directories):
~~~
#define YA_CRMATH_LIB_REPLACE  /* if defined cr_xxx/ya_xxx routines will replace standard C functions */
#include "../ya_crmath_lib/ya_crmath.h
~~~
If YA_CRMATH_LIB_REPLACE is not defined then these functions must be called as for example cr_cos(x), if it is defined then cos(x) will also use the cr_cos(x) function (which makes it simpler to add these functions into existing code).

As of 1v2, by default using YA_CRMATH_LIB_REPLACE will give the cr_xxx functions (as they give the same results as the ya_xxx functions, just faster). A "#if" in ya_crmath.h allows you to quickly swap to the ya_xxx functions if required, and both cr_xxx and ya_xxx functions can be called directly.

You will also need to compile and link to all the cr_*.c and ya_*.c files in the directory ya_crmath_lib (see the example compilation in the INSTALLATION section below).  
You must compile the cr_xxx functions even if you only use the ya_xxx functions, as the ya_xxx functions leverage capability within the cr_xxx.c files.

These functions optionally support errno - this can be configured in ya_crmath_config.h (by default they are configured not to use errno).
Also in ya_crmath_config.h you can select if the inexact flag in the floating point environment is set by cr_pow() (by default its configured so the inexact flag is not supported).

INSTALLATION 
============
Copy the files into a directory called ya_crmath_lib

A makefile and dev-c++ project file (ya_maths.dev) for the test program (main.c) is included.

A suitable gcc command line (for Windows or Linux) for the test program is:
~~~
gcc -O3 main.c cr_*.c ya_*.c ../my_printf/my_printf.c ../hr_timer/hr_timer.c -lm -lquadmath
~~~
This should give no warnings or errors, but will give a number of notes like:
~~~
cr_exp.c:71:11: note: '#pragma message: roundeven_finite(x) using C function'
   71 |   #pragma message( "roundeven_finite(x) using C function")
      |           ^~~~~~~
In file included from cr_pow.c:88:
cr_pow.h:76:11: note: '#pragma message: roundeven_finite(x) using C function'
   76 |   #pragma message( "roundeven_finite(x) using C function")
      |           ^~~~~~~
cr_sqrt.c:111:11: note: '#pragma message: mul64() using __int128'
  111 |   #pragma message( "mul64() using __int128")
      |           ^~~~~~~
~~~
These notes will not appear if NDEBUG is defined (-DNDEBUG as 1st argument to gcc command), they tell the user what options within the code are being used.

my_printf is available at https://github.com/p-j-miller/my_printf and is only needed for the test program (this is used as the Windows gcc port (mingw64) printf does not correctly print out long doubles). 

hr_timer is available at https://github.com/p-j-miller/hr_timer and again this is only needed for the test program.

ya_double_double.h is available at https://github.com/p-j-miller/ya_double_double

Note that the test program must be linked with -lquadmath (this is also not required in normal use of ya_crmath_lib).

The test program is run as "a" under windows, or "./a.out" under Linux. The tests typically take around 11 minutes to execute, with the tests for cr_cos and cr_sin the slowest.

The test programs checks each function with over 66 Million values.
Each function is checked against a higher accuracy version - either long double or __float128.

For example the expected output from the cr_sqrt() function tests is:
~~~
Testing cr_sqrt(x) vs __builtin_sqrtl(x) :
Checking values in special_vals[]...
searching for larger errors...
cr_sqrt(x) vs __builtin_sqrtl(x) max abs difference found was 7.44283e+137 (=54.000 bits) at 1.7976931348623157081e+308
 max relative error found was 1.11022e-16 (=53.000 bits) at 1.0000000000000144329
 So accuracy of approximation is 1.000 bits

1ulp at x=1.0000000000000144329, y=1.0000000000000071054 is 2.22045e-16
So accuracy of approximation vs __builtin_sqrtl(x) is 0.500 ulp
~~~
All tests are passed if the final line output by the test program is  :
~~~
**** All tests passed ****
~~~
The test program does require that long double is different from double (typically sizeof double=8 and sizeof long double = 12 or 16 - these are printed at the start of the test program), and that the compiler supports __float128's. The author mainly uses the winlibs gcc compiler on Windows ( https://winlibs.com/ ) and gcc on Linux and has tested this code using gcc versions between 13.3.0 and 16.2.0 . The test program will compile with C++Builder 13 CE with the Windows 64 bit(Modern) target, which uses a clang compiler - but this compiler makes long doubles the same a doubles so a number of errors are (incorrectly) reported when running the test program; however, the actual cr_xxx functions do work correctly.

The recommended compiler flags for x86 targets are 
~~~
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
~~~
MUSL license:
=============
musl as a whole is licensed under the following standard MIT license:

----------------------------------------------------------------------
Copyright © 2005-2020 Rich Felker, et al.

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

