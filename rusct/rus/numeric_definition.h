#ifndef __NUMERIC_DEFINITION_H__
#define __NUMERIC_DEFINITION_H__
#include <complex>
#include <gmpxx.h>
#include <mpfr.h>
typedef mpf_class real_t;
typedef mpz_class int_t;
typedef std::complex<real_t> complex_t;

static const mp_bitcnt_t HIGH_PRECISION_BITS = 1024;

inline void set_high_precision_defaults()
{
    mpf_set_default_prec(HIGH_PRECISION_BITS);
    mpfr_set_default_prec(HIGH_PRECISION_BITS);
}

inline real_t high_precision_pi()
{
    return real_t("3.141592653589793238462643383279502884197169399375105820974944592307816406286208"
                  "998628034825342117067982148086513282306647093844609550582231725359408128481117450284"
                  "102701938521105559644622948954930381964428810975665933446128475648233786783165271201"
                  "909145648566923460348610454326648213393607260249141273724587006606315588174881520920"
                  "962829254091715364367892590360011330530548820466521384146951941511609",
                  HIGH_PRECISION_BITS);
}

inline real_t abs(const complex_t &value)
{
    return sqrt(value.real() * value.real() + value.imag() * value.imag());
}

inline complex_t sqrt(const complex_t &value)
{
    if (value.imag() == 0)
    {
        if (value.real() >= 0)
            return complex_t(sqrt(value.real()), 0);

        return complex_t(0, sqrt(-value.real()));
    }

    real_t magnitude = abs(value);
    real_t real_part = sqrt((magnitude + value.real()) / 2);
    real_t imag_part = sqrt((magnitude - value.real()) / 2);
    if (value.imag() < 0)
        imag_part = -imag_part;

    return complex_t(real_part, imag_part);
}

static const real_t SQRT2("1.414213562373095048801688724209698078569671875376948073176679737990732478462107"
                          "038850387534327641572735013846230912297024924836055850737212644121497099935831413",
                          HIGH_PRECISION_BITS);

static const complex_t OMEGA(SQRT2 / 2, SQRT2 / 2);

static const real_t RHO = SQRT2;
static const real_t NU = SQRT2 + 1;

#endif // __NUMERIC_DEFINITION_H__
