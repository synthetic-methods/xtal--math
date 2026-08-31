#pragma once
#include "./any.hh"
#include "./root.hh"





XTAL_ENV_(push)
namespace xtal::process::math
{/////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////

template <int M_exp=1, int M_cut=0>	struct  roots;
template <int M_exp=1, int M_cut=0>	using   roots_t = process::confined_t<roots<M_exp>>;
template <int M_exp=1, int M_cut=0>
XTAL_VAL_(return,inline,let)
roots_f(auto &&o)
noexcept -> decltype(auto)
{
	return roots_t<M_exp, M_cut>{}.method(XTAL_REF_(o));
}


////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

template <int M_exp, int M_cut>
struct roots
{
	template <class S>
	class subtype : public bond::compose_s<S>
	{
		using S_ = bond::compose_s<S>;

	public:
		using S_::S_;

		template <auto ...Ns>
		XTAL_VAL_(return,inline,let)
		method(auto &&u) const
		noexcept -> auto
		requires different_q<decltype(u), decltype(objective_f(u))>
		{
			return method(objective_f(XTAL_REF_(u)));
		}
		template <auto ...Ns>
		XTAL_VAL_(return,inline,let)
		method(auto &&u) const
		noexcept -> auto
		requires      same_q<decltype(u), decltype(objective_f(u))>
		{
			using U = XTAL_ALL_(u);
			using W = atom::couple_t<U[2]>;
			XTAL_IF0
			XTAL_0IF (M_exp ==  1) {auto const n = root_f<-1, M_cut>(u); return W{u,       n};}
			XTAL_0IF (M_exp ==  2) {auto const n = root_f<-2, M_cut>(u); return W{u*n,     n};}
			XTAL_0IF (M_exp ==  3) {auto const n = root_f<-3, M_cut>(u); return W{u*n*n,   n};}
			XTAL_0IF (M_exp ==  4) {auto const n = root_f<-4, M_cut>(u); return W{u*n*n*n, n};}
			XTAL_0IF (M_exp == -1) {auto const n = root_f<-1, M_cut>(u); return W{n,       u};}
			XTAL_0IF (M_exp == -2) {auto const n = root_f<-2, M_cut>(u); return W{n,     n*u};}
			XTAL_0IF (M_exp == -3) {auto const n = root_f<-3, M_cut>(u); return W{n,   n*n*u};}
			XTAL_0IF (M_exp == -4) {auto const n = root_f<-4, M_cut>(u); return W{n, n*n*n*u};}
			XTAL_0IF (0 <   M_exp) {auto const n = root_f<-M_exp, M_cut, Ns...>(u); return W{u*monomial_f<+M_exp - 1>(n),n};}
			XTAL_0IF (M_exp <   0) {auto const n = root_f<+M_exp, M_cut, Ns...>(u); return W{n,monomial_f<-M_exp - 1>(n)*u};}
		}

	};
};


///////////////////////////////////////////////////////////////////////////////
}/////////////////////////////////////////////////////////////////////////////
XTAL_ENV_(pop)
