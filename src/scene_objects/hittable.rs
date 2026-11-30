use crate::geometry::coordinates::chart::{Chart, GeometryChart};
use crate::geometry::coordinates::conversion::CartesianConvertible;
use crate::geometry::geometry::Geometry;
use crate::geometry::point::Point;
use crate::rendering::error::RaytracerError;
use crate::rendering::integration::integrator::Step;
use crate::rendering::light::radiance::Radiance;
use crate::rendering::light::redshift::RayFrequencyData;
use crate::rendering::texture::{TemperatureData, UVCoordinates};

pub struct Intersection<C: Chart> {
    pub uv: UVCoordinates,
    /// The hit point, in any chart of the geometry's atlas: objects report it in the chart they
    /// are defined in, `Objects` transitions it into the chart of the segment.
    pub intersection_point: Point<C>,
    /// Segment parameter of the hit in [0, 1], from the segment's start to its end. Orders the
    /// hits of different objects along the ray.
    pub s: f64,
}

/// One integration step of a ray, from `start` to `end`, both in the same chart. Objects
/// intersect the curve between the two steps and report hits by the segment parameter.
pub struct Segment<C: GeometryChart> {
    pub start: Step<C>,
    pub end: Step<C>,
}

impl<C: GeometryChart> Segment<C> {
    pub fn new(start: &Step<C>, end: &Step<C>) -> Self {
        debug_assert_eq!(start.x.chart, end.x.chart);
        Segment {
            start: start.clone(),
            end: end.clone(),
        }
    }

    /// The same segment with both ends transitioned into `chart` through the atlas.
    pub fn in_chart(&self, chart: C) -> Segment<C> {
        Segment {
            start: self.start.in_chart(chart),
            end: self.end.in_chart(chart),
        }
    }
}

pub struct ColorComputationData<'a, C: Chart + CartesianConvertible> {
    pub uv: UVCoordinates,
    pub temperature_data: TemperatureData,
    /// Conserved per-ray frequency data; volumetric emitters use it to derive
    /// a per-sample redshift instead of the single per-intersection value in
    /// `temperature_data.redshift`.
    pub frequency: RayFrequencyData,
    pub remaining_steps: &'a [Step<C>],
}

pub trait Hittable<C: GeometryChart>: Sync {
    fn intersects(
        &self,
        segment: &Segment<C>,
        geometry: &dyn Geometry<Chart = C>,
    ) -> Option<Intersection<C>>;
    /// Integrated light and background transmittance. Surface implementations
    /// convert straight texture colors here; volumes return their marched light.
    fn color_at_uv(
        &self,
        color_computation_data: &ColorComputationData<C>,
        geometry: &dyn Geometry<Chart = C>,
    ) -> Result<Radiance, RaytracerError>;
    fn energy_of_emitter(
        &self,
        geometry: &dyn Geometry<Chart = C>,
        step: &Step<C>,
    ) -> Result<f64, RaytracerError>;
    fn temperature_of_emitter(
        &self,
        point: &Point<C>,
        geometry: &dyn Geometry<Chart = C>,
    ) -> Result<f64, RaytracerError>;
}
