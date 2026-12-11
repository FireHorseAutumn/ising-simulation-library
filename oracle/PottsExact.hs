module Main (main) where

import Data.List (intercalate, isSuffixOf)
import System.Environment (getArgs)

data Model = Model
  { modelQ :: Int,
    modelSize :: Int,
    modelBonds :: [(Int, Int, Double)],
    modelFields :: [[Double]]
  }

data Case = Case
  { caseId :: String,
    caseModel :: Model,
    caseTemperature :: Double
  }

data FieldDirective = Uniform Int Double | Override Int Int Double

data Builder = Builder
  { builderQ :: Maybe Int,
    builderSquare :: Maybe (Int, Int),
    builderSites :: Maybe Int,
    builderCoupling :: Double,
    builderEdges :: [(Int, Int, Double)],
    builderTemperature :: Maybe Double,
    builderFields :: [FieldDirective]
  }

emptyBuilder :: Builder
emptyBuilder = Builder Nothing Nothing Nothing 1.0 [] Nothing []

applyDirective :: Builder -> [String] -> Builder
applyDirective builder tokens = case tokens of
  ["potts", q] -> builder {builderQ = Just (read q)}
  ["square", width, height] -> builder {builderSquare = Just (read width, read height)}
  ["sites", size] -> builder {builderSites = Just (read size)}
  ["coupling", value] -> builder {builderCoupling = read value}
  ["edge", a, b, value] ->
    builder {builderEdges = (read a, read b, read value) : builderEdges builder}
  ["temperature", value] -> builder {builderTemperature = Just (read value)}
  ["field", state, value] ->
    builder {builderFields = Uniform (read state) (read value) : builderFields builder}
  ["field", site, state, value] ->
    builder
      { builderFields = Override (read site) (read state) (read value) : builderFields builder
      }
  [] -> builder
  _ -> error ("invalid directive: " ++ unwords tokens)

setAt :: Int -> a -> [a] -> [a]
setAt index value values
  | index < 0 || index >= length values = error "index outside model"
  | otherwise = take index values ++ [value] ++ drop (index + 1) values

applyField :: Int -> Int -> FieldDirective -> [[Double]] -> [[Double]]
applyField q size directive fields = case directive of
  Uniform state value
    | state < 0 || state >= q -> error "field state outside model"
    | otherwise -> map (setAt state value) fields
  Override site state value
    | site < 0 || site >= size -> error "field site outside graph"
    | state < 0 || state >= q -> error "field state outside model"
    | otherwise -> setAt site (setAt state value (fields !! site)) fields

fieldsFor :: Builder -> Int -> Int -> [[Double]]
fieldsFor builder q size =
  foldl
    (\fields directive -> applyField q size directive fields)
    (replicate size (replicate q 0.0))
    (reverse (builderFields builder))

squareBonds :: Int -> Int -> Double -> [(Int, Int, Double)]
squareBonds width height coupling =
  concat
    [ [(index, right, coupling), (index, down, coupling)]
    | y <- [0 .. height - 1],
      x <- [0 .. width - 1],
      let index = x + y * width,
      let right = ((x + 1) `mod` width) + y * width,
      let down = x + ((y + 1) `mod` height) * width
    ]

finalize :: String -> Builder -> Case
finalize name builder = case (builderQ builder, builderSquare builder, builderSites builder, builderTemperature builder) of
  (Nothing, _, _, _) -> error (name ++ ": missing potts directive")
  (_, Just _, Just _, _) -> error "use only one of square or sites"
  (_, _, _, Nothing) -> error (name ++ ": missing temperature")
  (Just q, Just (width, height), Nothing, Just temperature) ->
    let size = width * height
     in Case
          name
          (Model q size (squareBonds width height (builderCoupling builder)) (fieldsFor builder q size))
          temperature
  (Just q, Nothing, Just size, Just temperature) ->
    Case
      name
      (Model q size (reverse (builderEdges builder)) (fieldsFor builder q size))
      temperature
  (_, Nothing, Nothing, Just _) -> error (name ++ ": missing square or sites")

baseName :: String -> String
baseName path = reverse (takeWhile (/= '/') (reverse path))

fileCaseId :: String -> String
fileCaseId path
  | ".model" `isSuffixOf` base = take (length base - length ".model") base
  | otherwise = base
  where
    base = baseName path

parseCase :: String -> String -> Case
parseCase name content =
  finalize name (foldl applyDirective emptyBuilder directives)
  where
    withoutComment = takeWhile (/= '#')
    directives = filter (not . null) (map (words . withoutComment) (lines content))

loadCase :: String -> IO Case
loadCase path = do
  content <- readFile path
  pure (parseCase (fileCaseId path) content)

statesFor :: Int -> Int -> Int -> [Int]
statesFor q size configuration =
  [(configuration `div` (q ^ index)) `mod` q | index <- [0 .. size - 1]]

energy :: Model -> [Int] -> Double
energy model states = bondEnergy + fieldEnergy
  where
    bondEnergy =
      negate
        (sum [if states !! a == states !! b then coupling else 0.0 | (a, b, coupling) <- modelBonds model])
    fieldEnergy =
      negate (sum [(modelFields model !! site) !! state | (site, state) <- zip [0 ..] states])

counts :: Int -> [Int] -> [Int]
counts q states = [length (filter (== state) states) | state <- [0 .. q - 1]]

magnetization :: Int -> Int -> [Int] -> Double
magnetization q size states =
  fromIntegral (q * maximum (counts q states) - size) / fromIntegral (size * (q - 1))

average :: [Double] -> [Double] -> Double
average weights values = sum (zipWith (*) weights values) / sum weights

observables :: Case -> [String]
observables testCase =
  map show
    [ partitionFunction,
      meanEnergy,
      meanEnergySquared,
      meanMagnetization,
      meanMagnetizationSquared
    ]
    ++ [intercalate ";" (map show meanStateFractions)]
  where
    model = caseModel testCase
    q = modelQ model
    size = modelSize model
    temperature = caseTemperature testCase
    configurations = [statesFor q size configuration | configuration <- [0 .. q ^ size - 1]]
    energies = map (energy model) configurations
    magnetizations = map (magnetization q size) configurations
    minimumEnergy = minimum energies
    weights = [exp (negate (e - minimumEnergy) / temperature) | e <- energies]
    partitionFunction = exp (negate minimumEnergy / temperature) * sum weights
    meanEnergy = average weights energies
    meanEnergySquared = average weights (map (^ (2 :: Int)) energies)
    meanMagnetization = average weights magnetizations
    meanMagnetizationSquared = average weights (map (^ (2 :: Int)) magnetizations)
    meanStateFractions =
      [ average
          weights
          [fromIntegral (length (filter (== state) states)) / fromIntegral size | states <- configurations]
      | state <- [0 .. q - 1]
      ]

row :: Case -> String
row testCase =
  intercalate
    ","
    ( [ caseId testCase,
        show (modelQ model),
        show (modelSize model),
        show (length (modelBonds model)),
        show (caseTemperature testCase)
      ]
        ++ observables testCase
    )
  where
    model = caseModel testCase

main :: IO ()
main = do
  paths <- getArgs
  if null paths then error "PottsExact.hs requires model files" else pure ()
  cases <- mapM loadCase paths
  putStrLn "case,q,size,bonds,temperature,partition_function,mean_energy,mean_energy_squared,mean_magnetization,mean_magnetization_squared,mean_state_fractions"
  mapM_ (putStrLn . row) cases
