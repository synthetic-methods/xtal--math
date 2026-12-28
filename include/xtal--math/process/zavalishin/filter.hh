#pragma once
#include "./any.hh"

#include "./base.hh"
#include "../../atom/fourier/series.hh"
#include "../../scheme/zavalishin/distorted.hh"


XTAL_ENV_(push)
namespace xtal::process::math::zavalishin
{/////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////
/*!
\brief   Integrating filter using the Topology Preserving Transform (TPT).

Implementation outlined in _The Art of VA Synthesis_ by Vadim Zavalishin.

The non-linearity is supplied as a `process`-`template` using `scheme::math::zavalishin::distorted`.
The process must conform to the signature `<M_ism, M_car>`,
defining a stateless `method<N_var, ...>` within the `subtype`.

The parameters `M_ism` and `M_car` determine the type and return-value of shape, respectively.
`M_ism` is expected to yield convex/concave shapes for positive/negative valued,
and `M_car` is expected to return the slope when `== -1`.

\note    Despite the parameterization defined by `process::occurrence<filter<...>>`, `filter<...>::method` is
polymorphic and can accomodate up to the given cache-width (determined by `U_pole[N_pole][2]`).
For example, with base-types of `double` and `std::complex<double>` respectively,
the storage required is `16` and `32` bytes-per-pole.
*/
template <class ..._s>	struct  filter;
template <class ..._s>	concept filter_q = bond::tagged_as_p<filter, _s...>;


////////////////////////////////////////////////////////////////////////////////

template <class ..._s>
struct filter
{
	using    cotype = process::occurrence_t<filter>;
	using data_type = typename cotype::data_type;

	using superkind = bond::compose<bond::tag<filter>
	,	scheme::memorized<data_type[2]>
	,	base<_s...>
	>;
	template <class S>
	class subtype : public bond::compose_s<S, superkind>
	{
		using S_ = bond::compose_s<S, superkind>;
		using T_ = typename S_::self_type;

		template <int N_ism=0, int N_car=0, auto ...Ns>
		XTAL_VAL_(return,inline,set)
		distortion_(auto &&x, auto &&...oo)
		noexcept -> auto
		{
			auto instance = [] XTAL_1FN {
				if constexpr (scheme::math::zavalishin::distorted_q<S_>) {
					return typename S_::template distortion_t<N_ism, N_car>{};
				}
				else {
					return                         identity_t<N_ism, N_car>{};
				}
			}	();
			(void) instance.template method<std::in_place, Ns...>(XTAL_REF_(x), XTAL_REF_(oo)...);
			return instance;
		}
		template <int N_ism=0, int N_car=0, auto ...Ns>
		XTAL_VAL_(return,inline,set)
		distort_(auto &&x, auto &&...oo)
		noexcept -> auto
		{
			auto instance = distortion_<N_ism, N_car, Ns...>(x, oo...);
			return instance.template method<Ns...>(XTAL_REF_(x), XTAL_REF_(oo)...);
		}

		/*!
		Produces the element at the given index-plus-one, or one if out of bounds.
		*/
		template <int N_ind>
		XTAL_VAL_(inline,set)
		at_(auto &&etc)
		noexcept -> decltype(auto)
		{
			return get<N_ind>(XTAL_REF_(etc));
		}
		template <int N_ind>
		XTAL_VAL_(inline,set)
		at_(auto &&etc, auto &&val)
		noexcept -> decltype(auto)
		{
			XTAL_TYP_(let) F = fixed<XTAL_ALL_(etc)>;
			XTAL_TYP_(let) X = typename F::value_type;
			XTAL_VAL_(let) N =          F::extent();
			XTAL_IF0
			XTAL_0IF (in_v<(0 <= N_ind) and (N_ind < N)>) {return get<N_ind>(XTAL_REF_(etc));}
			XTAL_0IF (un_v<(0 <= N_ind) and (N_ind < N)>) {return          X(XTAL_REF_(val));}
		}
		template <int N_ind>
		XTAL_VAL_(inline,set)
		at1(auto &&etc)
		noexcept -> decltype(auto)
		{
			using X = typename fixed<decltype(etc)>::value_type;
			using U = unstruct_t<X>;
			return at_<N_ind>(XTAL_REF_(etc),  one);
		}
		template <int N_ind>
		XTAL_VAL_(inline,set)
		at0(auto &&etc)
		noexcept -> decltype(auto)
		{
			using X = typename fixed<decltype(etc)>::value_type;
			using U = unstruct_t<X>;
			return at_<N_ind>(XTAL_REF_(etc), zero);
		}
		/*!
		Produces `CoefficientList[#, {s, r}][[1 + ind, 1 + dex]] &` in the expansion of
		```m
		(1 + s)                             (* 1 == ord *)
		(1 + 2 r s + s^2)*(1 + s)^(ord - 2) (* 2 <= ord *)
		```
		*/
		template <int N_ord, int N_top> requires in_v<N_ord, 0> and in_v<N_top, N_top&1>
		XTAL_VAL_(inline,set)
		co_(constant_q auto ind, constant_q auto dex=constant_t<1>{})
		noexcept -> int
		{
			return 0;
		}
		template <int N_ord, int N_top> requires un_v<N_ord, 0> and in_v<N_top, N_top&1>
		XTAL_VAL_(inline,set)
		co_(constant_q auto ind, constant_q auto dex=constant_t<1>{})
		noexcept -> int
		{
			auto constexpr N_ind = XTAL_ALL_(ind)::value;
			auto constexpr N_dex = XTAL_ALL_(dex)::value;
			auto constexpr I_ind = modulo_v<N_ord, N_ind*signum_v<N_ord|1 - N_ind*2>>;
			auto constexpr I_ord = N_ord - 3;
			XTAL_IF0
			XTAL_0IF (0 == N_dex) {
				int o = 1;
				for (int i{I_ind}; ~--i;) {
					o *= I_ord - i;
					o += factorial_f(I_ind, i);
				}
				return o/factorial_f(I_ind);
			}
			XTAL_0IF (1 == N_dex and 0 == N_ind) {
				return 0;
			}
			XTAL_0IF (1 == N_dex and 1 <= N_ind) {
				int constexpr O = I_ord + 1;
				int constexpr I = I_ind - 1;
				static_assert(I <= O);
				return two*factorial_f(O, I)/factorial_f(O - I);
			}
		}


	public:// CONSTRUCT
		using S_::S_;

	public:// TYPE
		using data_type = typename S_::data_type;
		using order_attribute = typename S_::order_attribute;

	private:
		XTAL_VAL_(set) M_ord = 0 + data_type::size();
		XTAL_VAL_(set) M_lim = 1 + data_type::size();

	protected:// OPERATE
		using S_::self;

		template <int N_ord=M_ord, int N_top=0, auto ...Ns> requires (0 == N_ord)
		XTAL_VAL_(inline,let)
		method_impl(auto &&x
		,	auto &&...oo
		)	const
		noexcept -> atom::couple_t<XTAL_ALL_(x)[M_lim]>
		{
			return {XTAL_REF_(x)};
		}
		template <int N_ord=M_ord, int N_top=0, auto ...Ns> requires (1 <= N_ord)
		XTAL_VAL_(inline,let)
		method_impl(auto &&x
		,	auto &&...oo
		)	const
		noexcept -> atom::couple_t<XTAL_ALL_(x)[M_lim]>
		requires in_v<fixed_q<decltype(x)> and not atom::diagonal_q<decltype(x)>>
		{
			XTAL_TYP_(let) X  = XTAL_ALL_(x);
			XTAL_TYP_(let) U  = typename fixed<X>::value_type;
			XTAL_VAL_(let) N  =          fixed<X>::extent();
			XTAL_TYP_(let) Y  = atom::diagonal_t<U[N]>;
			XTAL_TYP_(let) X_ = atom::  couple_t<X[N_ord + 1]>;
			return xtd::qualify_cast<X_>(method_impl<N_ord, N_top, Ns...>
			      (xtd::qualify_cast<Y >(XTAL_REF_(x)), XTAL_REF_(oo)...));
		}
		template <int N_ord=M_ord, int N_top=0, auto ...Ns> requires (1 <= N_ord) and (0 != N_top)
		XTAL_VAL_(inline,let)
		method_impl(auto x
		,	unstruct_t<decltype(x)> u_warp
		,	atom::quantity_q<null_type[N_ord]> auto const &coeffs
		,	auto &&...oo
		)	const
		noexcept -> atom::couple_t<XTAL_ALL_(x)[M_lim]>
		requires un_v<fixed_q<decltype(x)> and not atom::diagonal_q<decltype(x)>>
		{
			static_assert(N_ord < M_lim);
			auto constexpr O_lim = N_ord - 0;
			auto constexpr O_max = N_ord - 1;
			using X      = XTAL_ALL_(x);
			using X_fit  = bond::fit<X>;
			using X_out  = atom::couple_t<X[M_lim]>;
			using X_sup  = atom::couple_t<X[N_ord + 1]>;
			using X_sub  = atom::couple_t<X[N_ord + 0]>;

			auto constexpr U_cut_ = cut_e<[] XTAL_1FN_(to) (-X_fit::ratio_f(1, 3))>;
			auto constexpr X_cut_ = cut_e<[] XTAL_1FN_(to) (-X_fit::diplo_f(0x10))>;
			auto constexpr X_cut  = cut_f<[] XTAL_1FN_(to) (-X_fit::diplo_f(0x10))>;
		//	TODO: Using `X_cut_` fails under `clang/RELEASE`.

			auto  memory = S_::template memory<X_sup>();
			auto &stated = get<0>(memory);
			X_out valued;
			X_sub derivs;
		//	Spanned...
			auto  states = stated.self(cardinal_constant_t<N_ord>{});
			auto  values = valued.self(cardinal_constant_t<N_ord>{});
			at_<N_ord>(valued) = at_<N_ord>(stated);

			U_cut_(u_warp); u_warp *= pade::tangy_f< 1,-1>(u_warp);

		//	Update `valued`:
			auto constexpr  K_sat = scheme::math::zavalishin::distorted_q<S_>;
			auto constexpr  K_max = K_sat * 2;
			auto constexpr  K_lim = K_max + 1;
			bond::seek_to_e<K_lim>([&] (auto const K)
			XTAL_0FN -> void {
				bond::seek_to_e<0 - N_ord>([&] (auto const O)
				XTAL_0FN -> void {
					auto &&[d0, d1] = distort_<K_sat, 2, Ns...>(at_<O + 1>(valued), oo...);
					at_<O>(valued) = term_f(at_<O>(stated), u_warp, XTAL_REF_(d0));
					at_<O>(derivs) =                                XTAL_REF_(d1) ;
				});
				X upper{x - at_<N_ord>(valued)};
				X lower{    at_<0    >(coeffs)};
				bond::seek_to_e<N_ord - 0>([&] (auto const O)
				XTAL_0FN -> void {
					lower = term_f(at1<O + 1>(coeffs), at_<O>(derivs), u_warp, XTAL_MOV_(lower));
				});
				upper -= X_cut(dot_f(coeffs, values));
				at_<N_ord>(valued) += upper/lower;
			});
			bond::seek_to_e<0 - N_ord>([&] (auto const O)
			XTAL_0FN -> void {
				auto &&d0 = distort_<K_sat, 0, Ns...>(at_<O + 1>(valued), oo...);
				at_<O>(valued) = term_f(at_<O>(stated), u_warp, XTAL_REF_(d0));
			});

		//	Accumulate `states`:
			bond::seek_to_e<N_ord + 0>([&] (auto const O)
			XTAL_0FN -> void {
				at_<O>(stated) = -term_f(at_<O>(stated), at_<O>(valued), -two);
			});
			at_<N_ord>(stated) = at_<N_ord>(valued);

		//	valued *= coeffs;//TODO: Provide option?
			return valued;
		}
		template <int N_ord=M_ord, int N_top=0, auto ...Ns> requires (1 <= N_ord) and (0 == N_top)
		XTAL_VAL_(inline,let)
		method_impl(auto x
		,	unstruct_t<decltype(x)> u_warp
		,	atom::quantity_q<null_type[N_ord]> auto const &coeffs
		,	auto &&...oo
		)	const
		noexcept -> atom::couple_t<XTAL_ALL_(x)[M_lim]>
		requires un_v<fixed_q<decltype(x)> and not atom::diagonal_q<decltype(x)>>
		{
			static_assert(N_ord < M_lim);
			using X     =  XTAL_ALL_(x);
			using U     =  typename fixed<decltype(coeffs)>::value_type;
			using U_fit =  bond::fit<U>;
			auto constexpr U0     = (U) 0;
			auto constexpr U1     = (U) 1;
			auto constexpr U_cut_ = cut_e<[] XTAL_1FN_(to) (-U_fit::ratio_f(1, 3))>;
			auto constexpr X_cut_ = cut_e<[] XTAL_1FN_(to) (-U_fit::diplo_f(0x10))>;
			auto constexpr X_cut  = cut_f<[] XTAL_1FN_(to) (-U_fit::diplo_f(0x10))>;
		//	TODO: Using `X_cut_` fails under `clang/RELEASE`.

			using X_sup = atom::couple_t<X[M_lim]>;
			using X_sub = atom::couple_t<X[N_ord]>;
			X_sup valued;
			auto  values = valued.self(cardinal_constant_t<N_ord>{});// Spanned...
			auto  memory = S_::template memory<X_sub, X_sub>();
			auto &states = get<0>(memory);
			auto &slopes = get<1>(memory);

			U_cut_(u_warp); u_warp *= pade::tangy_f< 1,-1>(u_warp);

		//	Denormalize `slopes` and initialize `valued`:
			at_<0>(valued) = at_<0>(coeffs);
			bond::seek_to_e<N_ord>([&] (auto const N)
			XTAL_0FN -> void {
				auto constexpr N0 = N - 0;
				auto constexpr N1 = N + 1;
				auto const &coeff = at1<N1>(coeffs);
				auto const &slope = at0<N1>(slopes);
				auto       &value = get<N1>(valued) =
					term_f(term_f(coeff, coeff, slope), u_warp, at_<N0>(valued));
			});
			at_<N_ord>(valued)  = root_f<-1>(XTAL_MOV_(at_<N_ord>(valued)));
			at_<N_ord>(valued) *= x - X_cut(dot_f(states, values));

		//	Update `valued` by iterating `slopes`:
			auto const       k_fun = distortion_<-1,-1, Ns...>(x, oo...);
			auto constexpr   K_ord = 2*scheme::math::zavalishin::distorted_q<S_>;
			bond::seek_to_e<-K_ord>([&] (auto const K)
			XTAL_0FN -> void {
				bond::seek_to_e<-N_ord>([&] (auto const N)
				XTAL_0FN -> void {
					auto constexpr N0 = N + 0;
					auto constexpr N1 = N + 1;
					auto const &coeff = at_<N0>(coeffs);
					auto       &slope = at_<N0>(slopes);
					auto const &state = at_<N0>(states);
					auto       &value = at_<N0>(valued);
					auto const &valve = at_<N1>(valued);
					value = X_cut(term_f(state, valve, u_warp));
					if constexpr (0 == N) slope = coeff;
					if constexpr (1 <= N) slope = coeff*k_fun.template method<Ns...>(value);
				});
				at_<N_ord>(valued) = x - X_cut(dot_f(slopes, values));
			});

		//	Accumulate `states` and carry distorted `slopes`:
			bond::seek_to_e<-N_ord>([&] (auto const N)
			XTAL_0FN -> void {
				auto constexpr N0 = N + 0;
				auto constexpr N1 = N + 1;
				auto const &coeff = at_<N0>(coeffs);
				auto       &slope = at_<N0>(slopes);
				auto       &state = at_<N0>(states);
				auto       &value = at_<N0>(valued);
				auto       &valve = at_<N1>(valued);
				value = X_cut(term_f(state, valve, u_warp));
				state =      -term_f(state, value,   -two) ;
				if constexpr (K_ord) {
					if constexpr (0 == N) slope =                                       U0;
					if constexpr (1 <= N) slope = k_fun.template method<Ns...>(value) - U1;
					if constexpr (1 <= N) valve = term_f(XTAL_MOV_(valve), value, slope*coeff);
				}
			});

		//	values *= coeffs;//TODO: Provide option?
			return valued;
		}

	public:// OPERATE
		template <int N_ord=M_ord, int N_top=0, auto ...Ns>
		XTAL_VAL_(inline,let)
		method(auto const &x
		,	atom::math::dot_q auto &&o
		,	auto &&...oo
		)	const
		noexcept -> decltype(auto)
		{
			return XTAL_REF_(o)*
				method<N_ord, N_top, Ns...>(XTAL_REF_(x), XTAL_REF_(oo)...);
		}

		template <int N_ord=M_ord, int N_top=0, auto ...Ns>
		XTAL_VAL_(inline,let)
		method(auto const &x
		,	unstruct_t<decltype(x)> u_warp
		,	atom::quantity_q<null_type[N_ord + 0]> auto &&coeffs
		,	auto &&...oo
		)	const
		noexcept -> decltype(auto)
		requires in_v<N_ord + 0, XTAL_ALL_(coeffs)::size()>
		{
			return method_impl<N_ord, N_top, Ns...>(XTAL_REF_(x),
				u_warp, XTAL_REF_(coeffs), XTAL_REF_(oo)...);
		}

		template <int N_ord=M_ord, int N_top=0, auto ...Ns>
		XTAL_VAL_(inline,let)
		method(auto const &x
		,	unstruct_t<decltype(x)> u_warp
		,	atom::quantity_q<null_type[N_ord + 1]> auto &&coeffs
		,	auto &&...oo
		)	const
		noexcept -> decltype(auto)
		{
			using X = XTAL_ALL_(x);
			using F = atom::math::fourier::series_t<X[N_ord]>;

			auto const [up, dn] = roots_f<N_ord>(get<N_ord>(coeffs));
			auto recoeffs = coeffs.twin(cardinal_constant_t<N_ord>{});
			recoeffs *= F{dn};
			u_warp   *=  (up);
			return method<N_ord, N_top, Ns...>(x, u_warp, XTAL_MOV_(recoeffs), XTAL_REF_(oo)...);
		}

	//	TODO: Move some of the specializations into `play`?

		template <int N_ord=M_ord, int N_top=0, auto ...Ns>
		XTAL_VAL_(inline,let)
		method(auto const &x
		,	unstruct_t<decltype(x)> u_warp
		,	atom::couple_q auto &&coeffs
		)	const
		noexcept -> decltype(auto)
		{
			using X = XTAL_ALL_(x);
			return method<N_ord, N_top, Ns...>(x, u_warp, XTAL_REF_(coeffs), unstruct_t<X>{one});
		}
		template <int N_ord=M_ord, int N_top=0, auto ...Ns>
		XTAL_VAL_(inline,let)
		method(auto &&x
		,	unstruct_t<decltype(x)> u_warp
		,	unstruct_t<decltype(x)> u_damp
		,	auto &&...oo
		)	const
		noexcept -> decltype(auto)
		{
			using X = XTAL_ALL_(x);
			using U = unstruct_t<X>;
			return method_impl<N_ord, N_top, Ns...>(XTAL_REF_(x), u_warp
			,	[a=cut_f<+1>(u_damp)]<auto ...I> (bond::seek_in_t<I...>)
					XTAL_0FN -> atom::couple_t<U[N_ord]> {
						constant_t<1> constexpr N1{};
						constant_t<0> constexpr N0{};
						return {term_f(
							co_<N_ord, N_top>(constant_t<I>{}, N0),
							co_<N_ord, N_top>(constant_t<I>{}, N1),
						a)...};
					}
				(bond::seek_to_t<N_ord>{})
			,	XTAL_REF_(oo)...
			);
		}

		/*!
		\brief   Produces the `gain` and `damp` parameters from
		         the supplied `phason` and the `complex_field_q` `s`.

		Requires `1 <= Abs@s && Re@s <= 0 && 0 <= Im@s`.
		*/
		template <auto ...Ns>
		XTAL_VAL_(return,inline,let)
		method(auto &&x, atom::math::phason_q auto &&t_
		,	atom::quantity_q auto &&s_
		,	auto &&...oo
		)	const
		noexcept -> decltype(auto)
		requires un_v<atom::math::phason_q<decltype(x)>>
		{
			auto &&[s_sig, s_mag] = XTAL_REF_(s_);
			return method<Ns...>(XTAL_REF_(x)
			,	     rate(XTAL_REF_(t_))*XTAL_REF_(s_mag).element()
			,	std::imag(XTAL_REF_(s_sig))
			,	XTAL_REF_(oo)...
			);
		}
		template <auto ...Ns>
		XTAL_VAL_(return,inline,let)
		method(atom::math::phason_q auto &&t_, auto &&x
		,	atom::quantity_q auto &&s_
		,	auto &&...oo
		)	const
		noexcept -> decltype(auto)
		requires un_v<atom::math::phason_q<decltype(x)>>
		{
			return method<Ns...>(XTAL_REF_(x), XTAL_REF_(t_), XTAL_REF_(s_), XTAL_REF_(oo)...);
		}

	public:// FUSE
		template <signed N_ion>
		XTAL_VAL_(return,inline,let)
		fuse(auto &&o)
		noexcept -> signed
		{
			return S_::template fuse<N_ion>(XTAL_REF_(o));
		}
		template <signed N_ion> requires in_v<N_ion, -1>
		XTAL_VAL_(return,inline,let)
		fuse(occur::stage_q auto &&o)
		noexcept -> signed
		{
			using rewind_type = occur::rewind_t<XTAL_ALL_(o)>;
			using rewind_node = typename S_::template head_t<rewind_type>;
			XTAL_IF0
			XTAL_0IF (complete_q<rewind_node>) {
				auto const &q = self().template head<rewind_type>().wind();
				if (1 != q and q == o) {
					S_::memory(constant_t<>{});
				}
			}
			return S_::template fuse<N_ion>(XTAL_REF_(o));
		}

	};
};


////////////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////////////
}/////////////////////////////////////////////////////////////////////////////


namespace xtal::process
{////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////

template <class ..._s>
struct occurrence<process::math::zavalishin::filter<_s...>>
{
	using superkind = occurrence<process::math::zavalishin::base<_s...>>;

	template <class S>
	class subtype : public bond::compose_s<S, superkind>
	{
		using S_ = bond::compose_s<S, superkind>;
		using T_ = typename S_::self_type;
		using U_ = typename S_::data_type;
		using V_ = unstruct_t<U_>;

	public:
		using S_::S_;

		using     gain_parameter = occur::  inferred_t<_s..., union GAIN, V_>;
		using     damp_parameter = occur::  inferred_t<_s..., union DAMP, V_>;
		using topology_attribute = occur::reinferred_t<_s..., union TOPOLOGY, bond::seek_in_t<0, 1>>;

		template <extent_type N_mask=1>
		struct dispatch : bond::compose<void
		,	typename T_::    order_attribute::template dispatch<N_mask>
		,	typename T_:: topology_attribute::template dispatch<N_mask>
		,	typename S_::                     template dispatch<N_mask>
		>	{};

	};
};


///////////////////////////////////////////////////////////////////////////
}/////////////////////////////////////////////////////////////////////////
XTAL_ENV_(pop)
