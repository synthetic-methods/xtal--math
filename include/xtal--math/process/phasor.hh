#pragma once
#include "./any.hh"

#include "../flow/dent.hh"
#include "../atom/phason.hh"



XTAL_ENV_(push)
namespace xtal::process::math
{/////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////

template <typename ..._s>	struct  phasor;
template <typename ..._s>	using   phasor_t = confined_t<phasor<_s...>>;
template <typename ..._s>	concept phasor_q = bond::tagged_as_p<phasor, _s...>;


////////////////////////////////////////////////////////////////////////////////
/*!
\brief   Manages a truncated fixed-point unit differential.

May be updated via the `dent` mechanism.
Provides evaluation/update via succession/replacement.

\todo    Attach a parameter to govern suboctave scaling?
*/
template <extra_vector_q A, typename ...As>
struct phasor<A, As...>
{
	static auto constexpr N = xtd::extent_v<A>;

	using U_phason = atom::math::phason_t<A>;
	using revalue_type = typename U_phason::revalue_type;
	using invalue_type = typename U_phason::invalue_type;
	using devalue_type = typename U_phason::devalue_type;
	using V_phason = atom::math::phason_t<invalue_type[N]>;

	using semikind = bond::compose<void
	//\
	,	refer<U_phason>
	,	cell::_detail::refer_implicit_conversion  <U_phason>
	,	cell::_detail::refer_equality             <U_phason>
	,	cell::_detail::refer_multiplicative_group <U_phason>
	,	typename flow::math::dent_s<U_phason>::template attach<>
	,	As...
	>;
	using superkind = bond::compose<bond::tag<phasor>
	,	semikind
	,	scheme::biased<constant_t<1>>
	>;
	template <class S>
	class subtype : public bond::compose_s<S, superkind>
	{
		static_assert(any_q<S>);
		using S_ = bond::compose_s<S, superkind>;
		using T_ = typename S_::self_type;
		using U_ = typename S_::head_type;

	public:// CONSTRUCT
		using S_::S_;

	public:// ACCESS
		using S_::self;
		using S_::head;

	//	NOTE: Defined in-case `refine_head` is bypassed...
		XTAL_FN4_(that) (S_, XTAL_VAL_(return,inline,explicit) operator U_,
			[] (auto &&that) XTAL_0FN_(to) (XTAL_REF_(that).head()))

		XTAL_VAL_(return,inline,set)
		bias()
		noexcept -> auto
		{
			return S_::template bias<revalue_type>();
		}

	public:// FLOW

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
				auto const &q = S_::template head<rewind_type>().wind();
				if (1 != q and q == o) {
					get<0>(head()) = zero;
				}
			}
			return S_::template fuse<N_ion>(XTAL_REF_(o));
		}

	public:// OPERATE
	//	TODO: Use `occur::quartz` to manage downsampling via integer multiplication.

		/*!
		\brief   Evaluation by succession.
		\todo    Override constructors to apply fractional `bias`.
		*/
		template <auto ...Ns> requires (0 == sizeof...(Ns))
		XTAL_VAL_(return,inline,let)
		method()
		noexcept -> decltype(auto)
		{
			using quartz_type = occur::quartz_t<>;
			if constexpr (complete_q<typename S_::template head_t<quartz_type>>) {
				auto const rate = S_::template head<quartz_type>().rate();
				auto &phi = ingress();
				auto  psi = phi.scaled(rate);
				return egress(psi.template apply<[] XTAL_1FN_(call) (bond::pack_f)>());
			}
			else {
				return egress(ingress());
			}
		}
		template <auto ...Ns> requires (0 == sizeof...(Ns))
		XTAL_VAL_(return,inline,let)
		method() const
		noexcept -> decltype(auto)
		{
			return const_cast<subtype &>(*this).
				template method<Ns...>();
		}
	//	/*!
	//	\brief   Evaluation by (possibly dented) replacement then succession.
	//	*/
	//	template <auto ...Ns> requires (0 == sizeof...(Ns))
	//	XTAL_VAL_(return,inline,let)
	//	method(fixed_shaped_q auto &&a)
	//	noexcept -> decltype(auto)
	//	{
	//		static_assert(fixed_shaped<decltype(a)>::extent() <= N);
	//		(void) S_::template flux<+1>(XTAL_REF_(a));
	//		return method();
	//	}
		/*!
		\returns The current differential after setting the stored frequency to `omega`.
		*/
		template <int N_root=1>
		XTAL_VAL_(return,inline,let)
		method(revalue_type omega)
		noexcept -> auto
		{
			using quartz_type = occur::quartz_t<>;
			if constexpr (complete_q<typename S_::template head_t<quartz_type>>) {
				omega *= S_::template head<quartz_type>().period();
			}
			auto &u_phi = head();
			u_phi[1] = U_phason::devalue_f(omega); return ++u_phi;
		}
		template <int N_root=1>
		XTAL_VAL_(return,inline,let)
		method(revalue_type omega) const
		noexcept -> auto
		{
			return const_cast<subtype &>(*this).
				template method<N_root>(XTAL_MOV_(omega));
		}
		/*!
		\returns The current differential after scaling the incoming `phi` by `co`.
		*/
		template <int N_root=1>
		XTAL_VAL_(return,inline,let)
		//\
		method(U_phason phi, revalue_type co)
		method(atom::math::phason_q auto phi, revalue_type omega)
		noexcept -> auto
		//	requires same_q<U_phason, typename S_::template head_t<ordinal_constant_t<1>>>
		{
		//	TODO: Use `memorized` `head`.
			auto &u_phi = head();
			phi *= omega; u_phi[1] = phi[1]; return ++u_phi;
		}
		template <int N_root=1>
		XTAL_VAL_(return,inline,let)
		method(atom::math::phason_q auto phi, revalue_type omega) const
		noexcept -> auto
		{
			return const_cast<subtype &>(*this).
				template method<N_root>(XTAL_MOV_(phi), XTAL_MOV_(omega));
		}

	protected:
		/*!
		\brief   Evaluation by succession.
		*/
		XTAL_VAL_(return,inline,let)
		ingress()
		noexcept -> decltype(auto)
		{
			XTAL_IF0
			XTAL_0IF (1 == bias()) {return ++head();}
			XTAL_0IF_(else)        {return   head();}
		};
		template <class Y>
		XTAL_VAL_(return,inline,let)
		egress(Y &&y)
		noexcept -> auto
		{
			XTAL_IF0
			XTAL_0IF (0 == bias()) {return (void) ++head(), XTAL_REF_(y);}
			XTAL_0IF_(else)        {return                  XTAL_REF_(y);}
		};

	public:
		template <extent_type N_mask=1>
		struct prefix
		{
			using superkind = defer<T_>;

			template <class R>
			class subtype : public bond::compose_s<R, superkind>
			{
				using R_ = bond::compose_s<R, superkind>;

			public:// CONSTRUCT
				using R_::R_;

			public:// OPERATE
				template <auto ...Ns>
				XTAL_VAL_(return,inline,let)
				method(auto &&...oo) const
				noexcept -> decltype(auto)
				{
				//	TODO: Filter against `N_mask`!
				//	NOTE: Must use indentation to update frequency!
					auto &phi_ = S_::head();
					return R_::template method<Ns...>(phi_(), XTAL_REF_(oo)...);
				}

			};
		};

	};
	template <class S> requires phasor_q<bond::compose_s<S, semikind>>
	class subtype<S> : public bond::compose_s<S, semikind>
	{
		static_assert(any_q<S>);
		using S_ = bond::compose_s<S, semikind>;
		using U_ = typename S_::head_type;

	public:// ACCESS
		using S_::S_;
		using S_::self;
		using S_::head;

	public:// OPERATE
		/*!
		\returns The current differential after scaling the incoming `phi` by `co`.
		*/
		template <int N_root=1>
		XTAL_VAL_(return,let)
		method(U_phason phi, revalue_type co)
		noexcept -> auto
		requires same_q<U_phason, typename S_::template head_t<ordinal_constant_t<1>>>
		{
			static_assert(2 == U_phason::size());
			auto &u_phi = S_::template head<constant_t<1>>();
			auto &v_phi = S_::template head<constant_t<0>>();
		//	Calculates the deviation of `phi[0]` w.r.t. phi[1],
		//	using the difference in `phi[1]` to determine the threshold for reset.

			u_phi[1]  = phi[1]; ++u_phi; auto i_phi = bond::math::bit_sign_f<devalue_type>(u_phi[0] == phi[0]);
			u_phi[0]  = phi[0];     phi *= co;
			v_phi[1]  = phi[1]; ++v_phi;
			v_phi[0] &= ~i_phi;
			v_phi[0] |=  i_phi&u_phi[0];

			return v_phi;
		}

	//	NOTE:	Defined in-case `refine_head` is bypassed...
		XTAL_FN4_(that) (S_, XTAL_VAL_(return,inline,implicit)
			operator U_, [] XTAL_1FN_(dot) (head()))

	};
};


///////////////////////////////////////////////////////////////////////////////
}/////////////////////////////////////////////////////////////////////////////


namespace xtal::process
{////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////

template <class ..._s>
struct occurrence<process::math::phasor<_s...>>
{
	using superkind = occurrence<>;

	template <class S>
	class subtype : public bond::compose_s<S, superkind>
	{
		using S_ = bond::compose_s<S, superkind>;
		using T_ = typename S_::self_type;

	public:
		using S_::S_;

		using scale_type = occur::inferred_t<union scale, float>;

		template <extent_type N_mask=1>
		struct dispatch : bond::compose<void
		,	typename T_::index_type::template dispatch<N_mask>
		,	typename S_            ::template dispatch<N_mask>
		>	{};

	};
};
template <extra_scalar_q A>
struct occurrence<process::math::phasor<A>> : occurrence<process::math::phasor<A[2]>>
{
};
template <>
struct occurrence<process::math::phasor< >> : occurrence<process::math::phasor<typename bond::fit<>::alpha_type>>
{
};


///////////////////////////////////////////////////////////////////////////
}/////////////////////////////////////////////////////////////////////////
XTAL_ENV_(pop)
