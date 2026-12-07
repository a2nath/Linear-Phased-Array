#pragma once
#include <cmath>
#include <smmintrin.h>
#include <immintrin.h>
#include "common.h"

namespace network_package
{
	/* sync variables between station and Cuda code */
	extern bool gfx_update;
	extern bool sim_update;

	/* keep track of sinr and note the configurations and bindings in decreasing order of SINR */
	struct dataitem_t
	{
		unsigned ts_idx;
		double tx_power;
		double tx_alpha;
		Placements tx_pos, rx_pos;
		unsigned cow_id;
		unsigned sta_id;
		double sinr;

		friend std::ostream& operator<<(std::ostream& out, const dataitem_t& item)
		{
			out
				<< std::fixed
				<< std::setprecision(2)
				<< std::setprecision(2)
				<< std::fixed
				<< std::fixed
				<< std::fixed
				<< std::fixed
				<< std::setprecision(2);
			out
				<< "timeslot: " << item.ts_idx << "\t"
				<< "TX:" << item.cow_id << "->RX:" << item.sta_id << "\t"
				<< "power: " << rf_math::watt2dBm(item.tx_power) << "\t"
				<< "alpha: " << rf_math::rad2deg(item.tx_alpha) << "\t"
				<< "TX_placement: " << item.tx_pos.str2() << "\t"
				<< "RX_placement: " << item.rx_pos.str2() << "\t"
				<< "sinr: " << rf_math::lin2dB(item.sinr) << " dB";

			return out;
		}

		// Deleted copy constructor and copy assignment operator
		dataitem_t(const dataitem_t&) = delete;
		dataitem_t& operator=(const dataitem_t&) = delete;

		// Defaulted move constructor and move assignment operator
		dataitem_t(dataitem_t&&) noexcept = default;
		dataitem_t& operator=(dataitem_t&& other) noexcept = default;

		dataitem_t(
			const unsigned& ts_idx,
			const unsigned& icow_id,
			const double& tx_ipower,
			const double& tx_alpha,
			const Placements& tx_pos,
			const unsigned& rx_id,
			const Placements& rx_pos,
			const double& isinr)
			:
			ts_idx(ts_idx),
			tx_power(tx_ipower),
			tx_alpha(tx_alpha),
			tx_pos(tx_pos),
			rx_pos(rx_pos),
			cow_id(icow_id),
			sta_id(rx_id),
			sinr(isinr)
		{}
	};

	struct data_comparator
	{
		bool operator()(const dataitem_t& p1, const dataitem_t& p2) const
		{
			return p1.sinr < p2.sinr; // descending order
		}
	};

	/* Linear Phase Array Antenna */
	class AAntenna
	{
		const int instance_id;
		const Settings initial;
		Settings current;

	public:
		bool full_re_init;

		const Settings& settings() const
		{
			return current;
		}

		/* set power in watts */
		void set_power(const double& power_watts)
		{
			current.power = power_watts;
		}

		/* get power in watts */
		float& get_power()
		{
			return current.power;
		}

		/* get alpha in rads */
		float& getAlpha()
		{
			return current.alpha;
		}

		/* sett panel count in the antenna array */
		void set_antpanelcount(const unsigned& count)
		{
			current.panel_count = count;
			full_re_init = true;
		}

		/* get panel count in the antenna array */
		const unsigned& antpanelcount() const
		{
			return current.panel_count;
		}

		/* set wavelength in meters */
		void set_antlambda(const double& meters_lambda)
		{
			current.lambda = meters_lambda;
			full_re_init = true;
		}

		/* get wavelength in meters */
		float& antlambda()
		{
			return current.lambda;
		}

		/* set the physical antenna panel spacing in meters */
		void set_antspacing(const double& meters_separation)
		{
			current.spacing = meters_separation;
			full_re_init = true;
		}

		/* get the physical antenna panel spacing in meters */
		float& antspacing()
		{
			return current.spacing;
		}

		/* set the physical antenna direction in rads */
		void rotate_cow_at(const double& rads_direction)
		{
			current.theta_c = rads_direction;
			full_re_init = true;
		}

		/* get the physical antenna direction */
		float& beamdir()
		{
			return current.theta_c;
		}

		/* set the physical size in meters */
		void set_antdim(const antennadim& meters_dim)
		{
			current.antenna_dims = meters_dim;
			full_re_init = true;
		}

		/* get the physical size in meters */
		const antennadim antdim() const
		{
			return current.antenna_dims;
		}

		void set_alpha(const double& dir_rads)
		{
			current.alpha = dir_rads;
		}

		void set_location(const Placements& new_location)
		{
			current.location = new_location;
			full_re_init = true;
		}

		void reset()
		{
			current = initial;
			full_re_init = true;
		}

		~AAntenna() {}

		AAntenna(
			const unsigned& init_panel_count,
			const double& init_lambda,
			const double& init_antenna_spacing,
			const double& init_antenna_orientation_rads,
			const Placements& init_location,
			const antennadim& init_antdims);
	};
};
