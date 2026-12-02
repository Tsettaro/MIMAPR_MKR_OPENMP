#include <cuda_runtime.h>

#include "cuda_solver.hpp"
#include "geometry.hpp"
#include "mesh.hpp"
#include "timing.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace {

void checkCuda(cudaError_t status, const char* operation) {
    if (status != cudaSuccess)
        throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
}

// Frees GPU memory on a normal return and when a CUDA call fails.
template<class T>
class DeviceArray {
public:
    explicit DeviceArray(size_t size) : size_(size) {
        if (size_ > 0)
            checkCuda(cudaMalloc(&data_, size_ * sizeof(T)), "cudaMalloc");
    }

    explicit DeviceArray(const std::vector<T>& values) : DeviceArray(values.size()) {
        if (size_ > 0)
            checkCuda(cudaMemcpy(data_, values.data(), size_ * sizeof(T), cudaMemcpyHostToDevice),
                      "Copy input to GPU");
    }

    ~DeviceArray() { if (data_) cudaFree(data_); }
    DeviceArray(const DeviceArray&) = delete;
    DeviceArray& operator=(const DeviceArray&) = delete;

    T* get() const { return data_; }

    std::vector<T> download() const {
        std::vector<T> result(size_);
        if (size_ > 0)
            checkCuda(cudaMemcpy(result.data(), data_, size_ * sizeof(T), cudaMemcpyDeviceToHost),
                      "Copy result to CPU");
        return result;
    }

private:
    size_t size_;
    T* data_ = nullptr;
};

__global__ void explicitStep(int n, const int* offsets, const int* columns, const double* values,
                             const double* source, double dt, const double* previous, double* next) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n)
        return;

    double sum = 0.0;
    for (int j = offsets[i]; j < offsets[i + 1]; ++j)
        sum += values[j] * previous[columns[j]];
    next[i] = previous[i] + dt * (sum + source[i]);
}

struct BoundaryNode {
    int firstWeight, endWeight;
    double fixedValue;
};

struct BoundaryWeight {
    int node;
    double value;
};

struct Segment {
    int firstEquation, count;
    int lowerBoundary, upperBoundary;
};

__device__ double boundaryTemperature(const BoundaryNode& boundary, const BoundaryWeight* weights,
                                      const double* previous) {
    double temperature = boundary.fixedValue;
    for (int i = boundary.firstWeight; i < boundary.endWeight; ++i)
        temperature += weights[i].value * previous[weights[i].node];
    return temperature;
}

__global__ void thomasSweep(int count, const Segment* segments, const SweepEquation* equations,
                            const BoundaryNode* boundaries, const BoundaryWeight* weights,
                            const double* previous, double* next, double* maxResiduals) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count)
        return;

    // Each thread solves one segment from one boundary to the other.
    const Segment segment = segments[i];
    const SweepEquation* line = equations + segment.firstEquation;
    const double firstSource = line[0].lower *
        boundaryTemperature(boundaries[segment.lowerBoundary], weights, previous);
    const double lastSource = line[segment.count - 1].upper *
        boundaryTemperature(boundaries[segment.upperBoundary], weights, previous);
    const double residual = solveSweepLine(line, segment.count, firstSource, lastSource, previous, next);

    // Keep a nonfinite residual so the CPU catches it after the run.
    if (!isfinite(residual) || residual > maxResiduals[i])
        maxResiduals[i] = residual;
}

std::vector<Vec> downloadHistory(const DeviceArray<double>& history, int n, int steps) {
    const Vec flat = history.download();
    std::vector<Vec> layers;
    layers.reserve(size_t(steps) + 1);
    for (int step = 0; step <= steps; ++step) {
        const auto first = flat.begin() + size_t(step) * n;
        layers.emplace_back(first, first + n);
    }
    return layers;
}

} // namespace

void initializeCuda() {
    checkCuda(cudaFree(nullptr), "Initialize CUDA");
}

std::vector<Vec> runCudaExplicit(const CSR& op, const Vec& source, int steps, int substeps, double dt) {
    const int n = int(source.size());
    const DeviceArray<int> offsets(op.ptr), columns(op.col);
    const DeviceArray<double> values(op.val), forcing(source), scratch(n);
    const DeviceArray<double> history((size_t(steps) + 1) * n);
    constexpr int threads = 256;
    const int blocks = (n + threads - 1) / threads;

    {
        const ForTimer timer;
        checkCuda(cudaMemset(history.get(), 0, n * sizeof(double)), "Set initial temperature");
        for (int step = 1; step <= steps; ++step) {
            const double* previous = history.get() + size_t(step - 1) * n;
            double* current = history.get() + size_t(step) * n;

            for (int substep = 1; substep <= substeps; ++substep) {
                // Alternate the buffers so the last substep writes into the saved layer.
                double* next = (substeps - substep) % 2 == 0 ? current : scratch.get();
                explicitStep<<<blocks, threads>>>(n, offsets.get(), columns.get(), values.get(),
                                                  forcing.get(), dt / substeps, previous, next);
                checkCuda(cudaGetLastError(), "Launch explicit step");
                previous = next;
            }
        }
        checkCuda(cudaDeviceSynchronize(), "Finish explicit calculation");
    }
    return downloadHistory(history, n, steps);
}

std::vector<Vec> runCudaImplicit(const Mesh& mesh, const DirectionalSweep& alongX,
                                 const DirectionalSweep& alongY, int steps, double& maxResidual) {
    // Pack the same equations that DirectionalSweep uses on the CPU.
    std::vector<Segment> segments;
    std::vector<SweepEquation> equations;
    for (const DirectionalSweep* sweep : {&alongX, &alongY}) {
        for (const auto& line : sweep->lines()) {
            segments.push_back({int(equations.size()), int(line.equations.size()),
                                line.lowerBoundary - mesh.n, line.upperBoundary - mesh.n});
            equations.insert(equations.end(), line.equations.begin(), line.equations.end());
        }
    }

    // Fixed boundaries have no weights. Other temperatures are weighted sums.
    std::vector<BoundaryNode> boundaries;
    std::vector<BoundaryWeight> weights;
    for (size_t i = mesh.n; i < mesh.nodes.size(); ++i) {
        const Node& node = mesh.nodes[i];
        const int first = int(weights.size());
        const bool fixed = fixedTemperature(node.kind);
        if (!fixed) {
            for (auto [index, weight] : node.weights)
                weights.push_back({index, weight});
        }
        boundaries.push_back({first, int(weights.size()), fixed ? node.value : 0.0});
    }

    const DeviceArray<Segment> gpuSegments(segments);
    const DeviceArray<SweepEquation> gpuEquations(equations);
    const DeviceArray<BoundaryNode> gpuBoundaries(boundaries);
    const DeviceArray<BoundaryWeight> gpuWeights(weights);
    const DeviceArray<double> residuals(segments.size()), intermediate(mesh.n);
    const DeviceArray<double> history((size_t(steps) + 1) * mesh.n);
    const int xCount = int(alongX.lines().size()), yCount = int(alongY.lines().size());
    constexpr int threads = 32;

    {
        const ForTimer timer;
        checkCuda(cudaMemset(history.get(), 0, mesh.n * sizeof(double)), "Set initial temperature");
        checkCuda(cudaMemset(residuals.get(), 0, segments.size() * sizeof(double)), "Set initial residuals");
        for (int step = 1; step <= steps; ++step) {
            const double* previous = history.get() + size_t(step - 1) * mesh.n;
            double* current = history.get() + size_t(step) * mesh.n;

            // Both launches use the default CUDA stream, so Y starts after X is done.
            thomasSweep<<<(xCount + threads - 1) / threads, threads>>>(
                xCount, gpuSegments.get(), gpuEquations.get(), gpuBoundaries.get(),
                gpuWeights.get(), previous, intermediate.get(), residuals.get());
            checkCuda(cudaGetLastError(), "Launch X sweep");

            thomasSweep<<<(yCount + threads - 1) / threads, threads>>>(
                yCount, gpuSegments.get() + xCount, gpuEquations.get(), gpuBoundaries.get(),
                gpuWeights.get(), intermediate.get(), current, residuals.get() + xCount);
            checkCuda(cudaGetLastError(), "Launch Y sweep");
        }
        checkCuda(cudaDeviceSynchronize(), "Finish implicit calculation");
    }

    for (double residual : residuals.download()) {
        if (!std::isfinite(residual) || residual > 1e-10)
            throw std::runtime_error("Tridiagonal sweep residual too large");
        maxResidual = std::max(maxResidual, residual);
    }
    return downloadHistory(history, mesh.n, steps);
}
