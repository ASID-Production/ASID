// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <chrono>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "BaderOperator.h"

namespace cpplib::qtaim {

using Point = geometry::Point<double>;

// Owns the prepared images, borrows immutable, already converted splines.
// The spline container must outlive this object and must not be modified.
class PeriodicSplineField {
public:
    PeriodicSplineField(const geometry::Cell<double>& cell,
                        const std::vector<Point>& fractional_atoms,
                        const std::vector<uint32_t>& spline_ids,
                        const std::vector<RadialSpline>& splines)
        : to_cart_(cell.fracToCart()), to_frac_(cell.cartToFrac()), splines_(splines) {
        if (fractional_atoms.empty() || fractional_atoms.size() != spline_ids.size())
            throw std::invalid_argument("QTAIM: inconsistent atom arrays");
        for (size_t i = 0; i < 9; ++i)
            if (!std::isfinite(to_cart_[i]) || !std::isfinite(to_frac_[i]))
                throw std::invalid_argument("QTAIM: nonfinite cell");
        std::vector<Point> atoms = fractional_atoms;
        double cutoff = 0;
        for (size_t i = 0; i < atoms.size(); ++i) {
            const auto id = spline_ids[i];
            if (id >= splines.size() || !std::isfinite(splines[id].spline.radius()) ||
                !(splines[id].spline.radius() > 0))
                throw std::invalid_argument("QTAIM: missing spline support");
            cutoff = std::max(cutoff, splines[id].spline.radius());
            for (int j = 0; j < 3; ++j) {
                if (!std::isfinite(atoms[i][j]))
                    throw std::invalid_argument("QTAIM: nonfinite atom position");
                atoms[i][j] -= std::floor(atoms[i][j]);
            }
        }
        points_.initializeWithPeriodicImages(atoms, spline_ids, to_cart_, to_frac_, cutoff);
    }

    PeriodicSplineField(const geometry::Cell<double>&, const std::vector<Point>&,
                        const std::vector<uint32_t>&, std::vector<RadialSpline>&&) = delete;

    TripleDouble operator()(const Point& cartesian) const {
        auto fractional = to_frac_ * cartesian;
        for (int j = 0; j < 3; ++j) {
            if (!std::isfinite(fractional[j]))
                throw std::invalid_argument("QTAIM: nonfinite field query");
            fractional[j] -= std::floor(fractional[j]);
        }
        return CriticalPoint::CalculateEDinPoint(to_cart_ * fractional, points_, splines_);
    }

    size_t imageCount() const noexcept { return points_.x.size(); }

private:
    geometry::Matrix<double> to_cart_, to_frac_;
    const std::vector<RadialSpline>& splines_;
    PointsSoA<double> points_;
};

struct AttractorLabel {
    size_t atom = 0;
    std::array<int64_t, 3> image{};
    bool operator==(const AttractorLabel&) const = default;
};

enum class TraceStatus {
    ReachedAttractor, Stationary, BudgetExceeded, StepUnderflow, NonFinite, InvalidInput
};

struct TraceOptions {
    double initial_step = 0.05;       // Angstrom; normalized gradient flow
    double min_step = 1e-8;
    double max_step = 0.2;
    double position_tolerance = 1e-7; // Local step-doubling error, Angstrom
    double gradient_floor = 1e-12;   // electrons/Angstrom^4 for physical fields
    double max_length = 100;         // Angstrom
    size_t max_steps = 4096;
    size_t max_evaluations = 50000;
};

struct TraceResult {
    TraceStatus status = TraceStatus::InvalidInput;
    std::optional<AttractorLabel> attractor;
    Point position{}; // Unwrapped; images remain distinguishable
    size_t accepted_steps = 0, rejected_steps = 0, evaluations = 0;
    double path_length = 0, elapsed_seconds = 0;
};

// Diagnostic oracle, not a high-throughput basin assignment algorithm.
// capture(p) returns a label only inside a validated attractor neighborhood;
// otherwise nullopt. It must not assign the nearest atom unconditionally.
// Field/capture exceptions propagate; numerical failures have explicit statuses.
template<class Field, class Capture>
TraceResult traceGradient(const Field& field, const Point& start,
                          const Capture& capture, const TraceOptions& o = {}) {
    const auto begin = std::chrono::steady_clock::now();
    TraceResult r;
    r.position = start;
    auto finish = [&](TraceStatus status) {
        r.status = status;
        r.elapsed_seconds = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - begin).count();
        return r;
    };
    for (int i = 0; i < 3; ++i)
        if (!std::isfinite(start[i])) return finish(TraceStatus::InvalidInput);
    for (double v : {o.initial_step, o.min_step, o.max_step, o.position_tolerance,
                     o.max_length})
        if (!std::isfinite(v) || v <= 0) return finish(TraceStatus::InvalidInput);
    if (!std::isfinite(o.gradient_floor) || o.gradient_floor < 0 ||
        o.min_step > o.initial_step || o.initial_step > o.max_step ||
        !o.max_steps || !o.max_evaluations)
        return finish(TraceStatus::InvalidInput);

    enum class Evaluation { Ready, Stationary, BudgetExceeded, NonFinite };
    auto evaluate = [&](const Point& p, TripleDouble& v, Point& direction) {
        if (r.evaluations >= o.max_evaluations) return Evaluation::BudgetExceeded;
        for (int i = 0; i < 3; ++i)
            if (!std::isfinite(p[i])) return Evaluation::NonFinite;
        v = field(p);
        ++r.evaluations;
        if (!std::isfinite(v.val)) return Evaluation::NonFinite;
        for (int i = 0; i < 3; ++i)
            if (!std::isfinite(v.grad[i])) return Evaluation::NonFinite;
        for (double value : v.hess.upper)
            if (!std::isfinite(value)) return Evaluation::NonFinite;
        const auto norm = std::hypot(v.grad[0], v.grad[1], v.grad[2]);
        if (!std::isfinite(norm)) return Evaluation::NonFinite;
        if (norm <= o.gradient_floor) return Evaluation::Stationary;
        direction = v.grad / norm;
        return Evaluation::Ready;
    };
    auto failure = [](Evaluation status) {
        if (status == Evaluation::BudgetExceeded) return TraceStatus::BudgetExceeded;
        if (status == Evaluation::NonFinite) return TraceStatus::NonFinite;
        return TraceStatus::Stationary;
    };

    double h = o.initial_step;
    TripleDouble current;
    Point d;
    bool have_current = false;
    while (true) {
        if (auto label = capture(r.position)) {
            r.attractor = *label;
            return finish(TraceStatus::ReachedAttractor);
        }
        if (r.accepted_steps >= o.max_steps || r.path_length >= o.max_length)
            return finish(TraceStatus::BudgetExceeded);
        if (!have_current) {
            const auto s = evaluate(r.position, current, d);
            if (s != Evaluation::Ready) return finish(failure(s));
            have_current = true;
        }
        h = std::min(h, o.max_length - r.path_length);
        if (h < o.min_step) return finish(TraceStatus::StepUnderflow);

        // Explicit midpoint, one full step vs two half steps (second order).
        TripleDouble trial;
        Point mid_full, mid_half, half_direction, second_mid;
        auto s = evaluate(r.position + d * (h/2), trial, mid_full);
        if (s == Evaluation::Ready)
            s = evaluate(r.position + d * (h/4), trial, mid_half);
        Point half;
        if (s == Evaluation::Ready) {
            half = r.position + mid_half * (h/2);
            s = evaluate(half, trial, half_direction);
        }
        if (s == Evaluation::Ready)
            s = evaluate(half + half_direction * (h/4), trial, second_mid);
        if (s == Evaluation::BudgetExceeded || s == Evaluation::NonFinite)
            return finish(failure(s));
        double error = std::numeric_limits<double>::infinity();
        Point candidate{}, next_direction{};
        bool candidate_ready = false;
        if (s == Evaluation::Ready) {
            candidate = half + second_mid * (h/2);
            error = (candidate - (r.position + mid_full*h)).r() / 3;
            s = evaluate(candidate, trial, next_direction);
            if (s == Evaluation::BudgetExceeded || s == Evaluation::NonFinite)
                return finish(failure(s));
            candidate_ready = true;
        }
        const auto slack = 32 * std::numeric_limits<double>::epsilon() *
            std::max(1.0, std::abs(current.val));
        if (!candidate_ready || error > o.position_tolerance ||
            trial.val < current.val - slack) {
            ++r.rejected_steps;
            if (h <= o.min_step) return finish(TraceStatus::StepUnderflow);
            h = std::max(o.min_step, h/2);
            continue;
        }
        const double distance = (candidate - r.position).r();
        if (distance == 0) return finish(TraceStatus::StepUnderflow);
        r.position = candidate;
        r.path_length += h;
        ++r.accepted_steps;
        current = trial;
        d = next_direction;
        if (s == Evaluation::Stationary) {
            if (auto label = capture(r.position)) {
                r.attractor = *label;
                return finish(TraceStatus::ReachedAttractor);
            }
            return finish(TraceStatus::Stationary);
        }
        have_current = true;
        if (error < o.position_tolerance/8) h = std::min(o.max_step, 2*h);
    }
}

} // namespace cpplib::qtaim
