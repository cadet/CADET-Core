// =============================================================================
//  CADET
//  
//  Copyright © 2008-present: The CADET-Core Authors
//            Please see the AUTHORS.md file.
//  
//  All rights reserved. This program and the accompanying materials
//  are made available under the terms of the GNU Public License v3.0 (or, at
//  your option, any later version) which accompanies this distribution, and
//  is available at http://www.gnu.org/licenses/gpl.html
// =============================================================================

#include <json.hpp>
#include <inja.hpp>

#include <iostream>
#include <sstream>
#include <fstream>
#include <exception>
#include <algorithm>

/**
 * @file Provides a code generator tool using templates.
 * The data file is scanned for blocks enclosed by C++ multiline comment with two additional hash signs,
 * i.e., {slash}*<codegen> and </codegen>*{slash}. Each block is assumed to contain a JSON object that serves as data
 * for an inja template given in a separate file. The blocks are replaced by their template instantiations
 * and the result is written to file.
 * 
 * The template is taken from a file after the marker {slash}* <codegentemplate> *{slash}. If the marker is not
 * found, the full file is taken as template.
 * 
 * Everything outside the data blocks is copied verbatim, so line directives are emitted to keep that
 * part addressed by its position in the data file. Compiler diagnostics, debugger line tables and
 * coverage reports then name the file an author can edit instead of the generated copy. The
 * instantiated blocks are addressed by their position in the generated file, since a template engine
 * does not preserve lines and the text they came from cannot be pointed at.
 */

/**
 * @brief Reads a file into a string
 * @param [in] fileName Filename
 * @return Contents of the file
 */
std::string readFile(const std::string& fileName)
{
	std::ifstream in(fileName);
    std::ostringstream sstr;
    sstr << in.rdbuf();
    return sstr.str();
}

/**
 * @brief Extracts the template part from a string
 * @details Looks for the marker that defines the beginning of the template. If the marker is not
 *          present, the full string is taken as template.
 * @param [in,out] templateFile Template string that is modified to contain only the template on exit
 * @param [in] markerTemplate Marker for the beginning of the template
 */
void extractTemplate(std::string& templateFile, const std::string& markerTemplate)
{
	typedef typename std::string::size_type size_type;
	const size_type pos = templateFile.find(markerTemplate);
	if (pos == std::string::npos)
		return;

	templateFile = templateFile.substr(pos + markerTemplate.size());
}

/**
 * @brief Counts the lines a string occupies
 * @param [in] str String
 * @param [in] len Number of characters to consider
 * @return Number of complete lines
 */
std::string::size_type countLines(const std::string& str, std::string::size_type len)
{
	return static_cast<std::string::size_type>(std::count(str.begin(), str.begin() + static_cast<std::string::difference_type>(len), '\n'));
}

/**
 * @brief Escapes a path for use in a string literal
 * @param [in] path Path
 * @return Path with backslashes and quotes escaped
 */
std::string escapeForLiteral(const std::string& path)
{
	std::string out;
	out.reserve(path.size() + 8);
	for (char c : path)
	{
		if ((c == '\\') || (c == '"'))
			out.push_back('\\');
		out.push_back(c);
	}
	return out;
}

/**
 * @brief Writes a line directive that addresses the text that follows it
 * @details The directive occupies a line of its own, so a line is started first if the output does
 *          not end on one.
 * @param [in,out] output Output stream
 * @param [in] line Line number the next line of output is given
 * @param [in] fileName File the next line of output is attributed to
 */
void writeLineDirective(std::ostringstream& output, std::string::size_type line, const std::string& fileName)
{
	const std::string written = output.str();
	if (!written.empty() && (written[written.size() - 1] != '\n'))
		output << "\n";

	output << "#line " << line << " \"" << escapeForLiteral(fileName) << "\"\n";
}

/**
 * @brief Writes a line directive that addresses the generated file itself
 * @details Used for text that is not taken from the data file and therefore has no position there.
 * @param [in,out] output Output stream
 * @param [in] fileName Name of the generated file
 */
void writeSelfLineDirective(std::ostringstream& output, const std::string& fileName)
{
	const std::string written = output.str();
	std::string::size_type lines = countLines(written, written.size());

	// The directive is preceded by a line break if the output does not end on one, and occupies a
	// line of its own. The text that follows it therefore begins two lines below the last complete one.
	if (!written.empty() && (written[written.size() - 1] != '\n'))
		++lines;

	writeLineDirective(output, lines + 2, fileName);
}

/**
 * @brief Processes a data block using a template
 * @details Applies data to the template and inserts the results into the output stream.
 * @param [in] templateFile Template
 * @param [in] dataBlock Data block
 * @param [in,out] output Output stream
 */
void processData(const std::string& templateFile, const std::string& dataBlock, std::ostringstream& output)
{
	nlohmann::json data = nlohmann::json::parse(dataBlock);
	output << inja::render(templateFile, data);
}

int main(int argc, char** argv)
{
	if (argc != 4)
	{
		std::cout << "Usage: templateCodeGen <TemplateFile> <DataFile> <ResultFile>" << std::endl;
		return -1;
	}

	// Define markers
	const int markerSize = 11;
	const int markerEndSize = 12;
	char const* const markerBegin = "/*<codegen>";
	char const* const markerEnd = "</codegen>*/";
	const std::string markerTemplate = "/* <codegentemplate> */";

	// Read files
	const std::string templateFileName = argv[1];
	const std::string dataFileName = argv[2];
	std::string templateFile = "";
	std::string dataFile = "";

	try
	{
		templateFile = readFile(templateFileName);
		dataFile = readFile(dataFileName);
	}
	catch (const std::exception& e)
	{
		std::cerr << "ERROR: " << e.what() << std::endl;
		return -2;
	}

	// Extract template
	extractTemplate(templateFile, markerTemplate);

	// Write disclaimer as header
	std::ostringstream output;
	output << R"header(/***********************************************************
 * DO NOT EDIT. This file was generated by templateCodeGen from
 *   )header" << dataFileName << R"header(
 * using template 
 *   )header" << templateFileName << R"header(
 * Please edit either the data or the applied template.
 **********************************************************/
)header" << "\n";

	// Iterate over all data chunks
	typedef typename std::string::size_type size_type;
	const std::string resultFileName = argv[3];
	size_type prevEnd = 0;
	size_type pos = dataFile.find(markerBegin);
	while (pos != std::string::npos)
	{
		// Look for end of data chunk
		size_type posEnd = dataFile.find(markerEnd, pos + 1);

		// Found a chunk of data, process it
		if (posEnd != std::string::npos)
		{
			writeLineDirective(output, countLines(dataFile, prevEnd) + 1, dataFileName);
			output << dataFile.substr(prevEnd, pos - prevEnd);
			writeSelfLineDirective(output, resultFileName);
			try
			{
				processData(templateFile, dataFile.substr(pos + markerSize, posEnd - pos - markerSize), output);
			}
			catch (nlohmann::json::exception& e)
			{
				std::cerr << "JSON ERROR: " << e.what() << std::endl;
				return -3;
			}
			catch (const std::exception& e)
			{
				std::cerr << "ERROR: " << e.what() << std::endl;
				return -4;
			}
		}

		// Look for next data
		prevEnd = posEnd + markerEndSize;
		pos = dataFile.find(markerBegin, posEnd + 1);
	}
	writeLineDirective(output, countLines(dataFile, prevEnd) + 1, dataFileName);
	output << dataFile.substr(prevEnd);

	// Write to file
	std::ofstream outFile(resultFileName, std::ios_base::out | std::ios_base::trunc);
	outFile << output.str();

	return 0;
}
