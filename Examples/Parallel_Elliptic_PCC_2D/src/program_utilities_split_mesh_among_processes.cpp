// _LICENSE_HEADER_
//
// Copyright (C) 2019 - 2025.
// Terms register on the GPL-3.0 license.
//
// This file can be redistributed and/or modified under the license terms.
//
// See top level LICENSE file for more details.
//
// This file can be used citing references in CITATION.cff file.

#include "program_utilities.hpp"
#include "MpiParallelEnvironment.hpp"
#include "MetisUtilities.hpp"
#include "GraphUtilities.hpp"
#include "VTKUtilities.hpp"

namespace Polydim
{
  namespace examples
  {
    namespace Parallel_Elliptic_PCC_2D
    {
      namespace program_utilities
      {
        // ***************************************************************************
        std::vector<unsigned int> split_mesh_among_processes(Gedim::IMeshDAO& mesh)
        {
          const auto& process = Gedim::MpiParallelEnvironment::Process();

          std::vector<unsigned int> partitions(mesh.Cell2DTotalNumber(),
                                               0);

          if (process.Rank() == 0)
          {
            Gedim::GraphUtilities graphUtilities;
            Gedim::MetisUtilities metis_utilities;
            const auto network = metis_utilities.Mesh2DToDualGraph(mesh);

            Gedim::MetisUtilities::NetworkPartitionOptions partitionOptions;
            partitionOptions.PartitionType = Gedim::MetisUtilities::NetworkPartitionOptions::PartitionTypes::CutBalancing;
            partitionOptions.MasterWeight = 100;
            partitionOptions.NumberOfParts = process.NumberProcesses();

            partitions = metis_utilities.NetworkPartition(partitionOptions,
                                                          network.Network);

            Gedim::GeometryUtilitiesConfig geometry_utilities_config;
            Gedim::GeometryUtilities geometry_utilities(geometry_utilities_config);

            {
              std::string export_folder = "./TEST";
              Gedim::Output::CreateFolder(export_folder);

              Eigen::MatrixXd graphVertices = Eigen::MatrixXd::Zero(3, mesh.Cell2DTotalNumber());
              for (unsigned int c = 0; c < mesh.Cell2DTotalNumber(); c++)
              {
                const auto cell2D_vertices = mesh.Cell2DVerticesCoordinates(c);
                graphVertices.col(c) << geometry_utilities.PolygonBarycenter(cell2D_vertices);
              }

              const unsigned int graphNumEdges = network.Network.Adjacency.Cols.size();
              const std::vector<std::vector<unsigned int>> graphAdjacency =
                  metis_utilities.MetisAdjacencyToGraphAdjacency(network.Network.Adjacency);
              const Eigen::MatrixXi graphEdges = graphUtilities.GraphAdjacencyToGraphConnectivity(graphNumEdges, graphAdjacency);

              {
                Gedim::VTKUtilities exporter;

                std::vector<double> partition;
                partition.reserve(partitions.size());
                partition.assign(partitions.begin(),
                                 partitions.end());

                exporter.AddPoints(graphVertices,
                                   {
                                     {"partition",
                                     Gedim::VTPProperty::Formats::Cells,
                                     static_cast<unsigned int>(partition.size()),
                                     partition.data()}
                                   });

                exporter.Export(export_folder + "/Graph_Points.vtu");
              }

              {
                Gedim::VTKUtilities exporter;

                std::vector<double> property;
                property.reserve(network.Network.EdgesWeight.size());
                property.assign(network.Network.EdgesWeight.begin(),
                                network.Network.EdgesWeight.end());

                exporter.AddSegments(
                      graphVertices,
                      graphEdges,
                      {{"Weight", Gedim::VTPProperty::Formats::Cells, static_cast<unsigned int>(property.size()), property.data()}});

                exporter.Export(export_folder + "/Graph_Edges.vtu");
              }
            }
          }

          for (unsigned int cell_2D = 0; cell_2D < mesh.Cell2DTotalNumber(); ++cell_2D)
          {
            if (!mesh.Cell2DIsActive(cell_2D) ||
                partitions.at(cell_2D) == process.Rank())
              continue;

            mesh.Cell2DSetState(cell_2D, false);
          }

          return partitions;
        }
        // ***************************************************************************
      } // namespace program_utilities
    } // namespace Parallel_Elliptic_PCC_2D
  } // namespace examples
} // namespace Polydim
