#ifndef INPUT_READER_HPP
#define INPUT_READER_HPP

#include <map>
#include <string>
#include <vector>

/**
 * \brief Reads run parameters from a text file of `key = value` lines.
 *
 * Everything after `#` is a comment, and blank lines are skipped. Values are
 * converted when they are read, by typed getters that return a default for
 * keys the file does not set. Windows line endings are accepted.
 *
 * Example file:
 * \code
 * # grid
 * Nx = 127
 * Lx = 1.0
 * preconditioner = multigrid   # jacobi or multigrid
 * study_sizes = 15 31 63
 * \endcode
 */
class InputReader
{
public:
    // Constructor
    /**
     * \brief Reads and parses the file.
     * \param fileName Path of the input file.
     * \throws std::runtime_error if the file cannot be opened, or a line has no
     *         `=`, an empty key, or a key that already appeared.
     */
    explicit InputReader(const std::string &fileName);

    // Methods
    /// True if the file sets this key.
    bool Has(const std::string &key) const;

    /// Value as text, or defaultValue if the file does not set the key.
    std::string GetString(const std::string &key, const std::string &defaultValue) const;

    /**
     * \brief Value as an integer, or defaultValue if the file does not set the key.
     * \throws std::runtime_error if the value is not an integer.
     */
    int GetInt(const std::string &key, int defaultValue) const;

    /**
     * \brief Value as a floating-point number, or defaultValue if the file does not set the key.
     * \throws std::runtime_error if the value is not a number.
     */
    double GetDouble(const std::string &key, double defaultValue) const;

    /**
     * \brief Value as a list of whitespace-separated integers, or defaultValue if the file does not set the key.
     * \throws std::runtime_error if an entry is not an integer.
     */
    std::vector<int> GetIntList(const std::string &key, const std::vector<int> &defaultValue) const;

    /**
     * \brief Rejects keys the program does not use, which are usually typos.
     * \param knownKeys Every key the program reads.
     * \throws std::runtime_error naming the first unknown key.
     */
    void CheckKeys(const std::vector<std::string> &knownKeys) const;

private:
    // Variables
    std::string mFileName;                      ///< Path of the file, for error messages.
    std::map<std::string, std::string> mValues; ///< Raw text value of every key.
};

#endif
